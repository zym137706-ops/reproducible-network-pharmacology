"""Regression guards for the M3.3.2.1 PDBQT text checks.

These synthetic tests call the public ``write_ligand_pdbqt`` API and edit the real
Meeko text inside a patched writer, so the checks remain tied to Meeko 0.9.0 output.
"""

from __future__ import annotations

import pytest
from dock_ligand_support import ligand_protocol, registered_source, registry_row

from rnp.docking import prepare_ligand, write_ligand_pdbqt

pytest.importorskip("meeko", reason="Meeko is not installed (optional extra 'dock')")

import meeko  # noqa: E402


def prepared(smiles: str):
    protocol = ligand_protocol(force_field_optimize=False)
    preparation = prepare_ligand(
        protocol,
        registered_source(),
        embedding_seed=101,
        registry=[registry_row(smiles, "STR0001")],
    )
    assert preparation.record["status"] == "prepared", preparation.record["reason_codes"]
    return protocol, preparation


def patch_real_meeko_text(monkeypatch, edit):
    original = meeko.PDBQTWriterLegacy.write_string

    def write_string(setup, **kwargs):
        text, ok, error = original(setup, **kwargs)
        assert ok, error
        return edit(text), ok, error

    monkeypatch.setattr(meeko.PDBQTWriterLegacy, "write_string", write_string)


def glue_first_value(text: str, keyword: str) -> str:
    prefix = f"REMARK {keyword} "
    lines = text.splitlines()
    positions = [index for index, line in enumerate(lines) if line.startswith(prefix)]
    assert len(positions) == 1
    index = positions[0]
    lines[index] = f"REMARK {keyword}" + lines[index][len(prefix) :]
    return "\n".join(lines) + "\n"


def append_damaged_continuation(text: str, keyword: str) -> str:
    prefix = f"REMARK {keyword} "
    lines = text.splitlines()
    index = next(index for index, line in enumerate(lines) if line.startswith(prefix))
    lines.insert(
        index + 1,
        lines[index].replace(f"REMARK {keyword}", f"REMARK {keyword}JUNK", 1),
    )
    return "\n".join(lines) + "\n"


@pytest.mark.parametrize(
    ("edit", "keyword"),
    [
        (glue_first_value, "SMILES IDX"),
        (glue_first_value, "INDEX MAP"),
        (glue_first_value, "H PARENT"),
        (append_damaged_continuation, "INDEX MAP"),
    ],
    ids=["idx_glued", "index_map_glued", "h_parent_glued", "bad_continuation"],
)
def test_damaged_remark_keywords_block_missing_pdbqt_remark(monkeypatch, edit, keyword):
    protocol, preparation = prepared("CCO")
    patch_real_meeko_text(monkeypatch, lambda text: edit(text, keyword))

    result = write_ligand_pdbqt(protocol, preparation)

    assert result.status == "blocked"
    assert result.reason_codes == ("missing_pdbqt_remark",)
    assert result.pdbqt is None
    assert any(keyword in note and "damaged keyword" in note for note in result.notes)


@pytest.mark.parametrize(
    "score_line",
    [
        "REMARK Flexibility ScoreJUNK",
        "REMARK Flexibility Score:    0.000",
    ],
    ids=["junk", "meeko_shaped"],
)
def test_flexibility_score_cannot_bypass_torsdof_count(monkeypatch, score_line):
    protocol, preparation = prepared("CCO")

    def edit(text: str) -> str:
        lines = text.splitlines()
        lines.insert(lines.index("ROOT"), score_line)
        branch_count = sum(line.startswith("BRANCH ") for line in lines)
        torsdof_index = next(
            index for index, line in enumerate(lines) if line.startswith("TORSDOF ")
        )
        lines[torsdof_index] = f"TORSDOF {branch_count + 1}"
        return "\n".join(lines) + "\n"

    patch_real_meeko_text(monkeypatch, edit)
    result = write_ligand_pdbqt(protocol, preparation)

    assert result.status == "blocked"
    assert result.reason_codes == ("preparation_failed",)
    assert result.pdbqt is None
    assert any("Flexibility Score" in note for note in result.notes)


def test_occo_nested_torsion_tree_writes():
    protocol, preparation = prepared("OCCO")

    result = write_ligand_pdbqt(protocol, preparation)

    assert result.status == "written", result.notes
    assert result.torsdof == 3


@pytest.mark.parametrize(
    ("old", "new"),
    [
        ("BRANCH   1   4", "BRANCH   2   4"),
        ("BRANCH   4   5", "BRANCH   1   5"),
    ],
    ids=["closed_sibling_parent", "cross_level_parent"],
)
def test_occo_bad_torsion_tree_blocks_preparation_failed(monkeypatch, old, new):
    protocol, preparation = prepared("OCCO")

    def reparent(text: str) -> str:
        # Change both BRANCH and ENDBRANCH so their endpoints still agree.
        assert text.count(old) == 2
        return text.replace(old, new)

    patch_real_meeko_text(monkeypatch, reparent)

    result = write_ligand_pdbqt(protocol, preparation)

    assert result.status == "blocked"
    assert result.reason_codes == ("preparation_failed",)
    assert result.pdbqt is None
    assert any("immediate parent rigid group" in note for note in result.notes)
