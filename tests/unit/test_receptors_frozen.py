"""What the receptor check accepts as frozen input: only a complete acquisition whose files match.

A frozen file that was modified, truncated, removed or joined by an unexpected one is refused
before anything is read from it. A directory whose record says the run failed, or whose frozen
records describe another entry or accession, is refused as well; a record is never repaired.
"""

from __future__ import annotations

import hashlib
import json
from pathlib import Path

import pytest
from receptor_support import (
    ACCESSION,
    BASE,
    PAIR_ONE,
    PDB_ID,
    Spec,
    cif_text,
    entry_text,
    freeze,
    graphql_text,
    spec,
    uniprot_text,
)

from rnp.acquire.freeze import RECORD_FILENAME
from rnp.errors import InputError
from rnp.provenance import sha256_file
from rnp.receptors import ReceptorRequest, assess, open_acquisition


def req(pdb: str = PDB_ID, chain: str = "A") -> ReceptorRequest:
    return ReceptorRequest(PAIR_ONE, pdb, ACCESSION, chain)


def refuse(out: Path, *, pdb: str = PDB_ID) -> InputError:
    with pytest.raises(InputError) as caught:
        assess([req(pdb)], out, species="Homo_sapiens")
    return caught.value


def replace_frozen(out: Path, relative: str, body: bytes) -> None:
    """Replace a frozen file and bring the record's size and hash in line with it."""
    path = out / relative
    path.write_bytes(body)
    record_path = out / RECORD_FILENAME
    record = json.loads(record_path.read_text(encoding="utf-8"))
    for request in record["requests"]:
        if request["frozen_file"] == relative:
            request["bytes"] = len(body)
            request["sha256"] = hashlib.sha256(body).hexdigest()
    record_path.write_text(json.dumps(record), encoding="utf-8")


# --- the acquisition as it was written ----------------------------------------------------------
def test_an_acquisition_records_its_id_and_the_hash_of_every_frozen_file(tmp_path):
    out = freeze(tmp_path, BASE)
    acquisition = open_acquisition(out)
    assert acquisition.items() == ["9ZZZ:P00918"]
    item = acquisition.item(PDB_ID, ACCESSION)
    record_path = out / RECORD_FILENAME
    record = json.loads(record_path.read_text(encoding="utf-8"))
    assert item.acquisition_id == record["acquisition_id"]
    assert item.record_sha256 == sha256_file(record_path)
    assert set(item.files) == {"structure", "uniprot", "rcsb_entry", "rcsb_graphql"}
    assert item.files["structure"]["file"] == "9ZZZ/9ZZZ.cif"
    assert item.files["uniprot"]["file"] == "uniprot/P00918.json"
    assert item.files["structure"]["sha256"] == sha256_file(out / "9ZZZ" / "9ZZZ.cif")
    assert item.mmcif.name == PDB_ID
    assert item.entry["rcsb_id"] == PDB_ID


# --- tampering with a frozen file is refused before it is read ----------------------------------
def test_a_modified_frozen_file_is_refused(tmp_path):
    out = freeze(tmp_path, BASE)
    path = out / "9ZZZ" / "9ZZZ.cif"
    path.write_bytes(path.read_bytes() + b"\n")
    caught = refuse(out)
    assert "do not match acquisition_record.json" in caught.message
    details = "\n".join(caught.details)
    assert "9ZZZ/9ZZZ.cif has" in details and "the record says" in details
    assert "sha256 of 9ZZZ/9ZZZ.cif" in details


def test_a_truncated_frozen_file_is_refused(tmp_path):
    out = freeze(tmp_path, BASE)
    path = out / "uniprot" / "P00918.json"
    path.write_bytes(path.read_bytes()[:10])
    caught = refuse(out)
    assert any("uniprot/P00918.json has" in detail for detail in caught.details)


def test_a_missing_frozen_file_is_refused(tmp_path):
    out = freeze(tmp_path, BASE)
    (out / "9ZZZ" / "rcsb_entry.json").unlink()
    caught = refuse(out)
    assert any("frozen file 9ZZZ/rcsb_entry.json is missing" in detail for detail in caught.details)


def test_an_unexpected_file_in_the_acquisition_is_refused(tmp_path):
    out = freeze(tmp_path, BASE)
    (out / "notes.txt").write_text("added later", encoding="utf-8")
    caught = refuse(out)
    assert "notes.txt: unexpected file not listed in the record" in caught.details


def test_an_acquisition_that_failed_is_refused(tmp_path):
    out = freeze(tmp_path, BASE, fail=("rcsb_graphql",))
    caught = refuse(out)
    assert "only a complete acquisition can be assessed" in caught.message
    assert caught.details == ["9ZZZ:P00918: failed"]


# --- a frozen record that describes something else is refused ------------------------------------
def test_a_frozen_mmcif_of_another_entry_is_refused(tmp_path):
    out = freeze(tmp_path, BASE)
    replace_frozen(out, "9ZZZ/9ZZZ.cif", cif_text(spec(cif_block="8ABC")).encode("utf-8"))
    caught = refuse(out)
    assert "the mmCIF block is data_8ABC, not data_9ZZZ" in caught.message


def test_a_frozen_uniprot_record_of_another_accession_is_refused(tmp_path):
    out = freeze(tmp_path, BASE)
    replace_frozen(
        out, "uniprot/P00918.json", uniprot_text(spec(accession="P07751")).encode("utf-8")
    )
    caught = refuse(out)
    assert "the UniProt record describes 'P07751', not P00918" in caught.message


def test_a_frozen_entry_record_of_another_entry_is_refused(tmp_path):
    out = freeze(tmp_path, BASE)
    replace_frozen(out, "9ZZZ/rcsb_entry.json", entry_text(spec(entry_id="8ABC")).encode("utf-8"))
    caught = refuse(out)
    assert "the RCSB entry describes '8ABC', not 9ZZZ" in caught.message


def test_a_frozen_graphql_record_of_another_entry_is_refused(tmp_path):
    out = freeze(tmp_path, BASE)
    replace_frozen(
        out, "9ZZZ/rcsb_graphql.json", graphql_text(spec(graphql_id="8ABC")).encode("utf-8")
    )
    caught = refuse(out)
    assert "the RCSB GraphQL record describes '8ABC', not 9ZZZ" in caught.message


def test_a_frozen_record_that_is_not_json_is_refused(tmp_path):
    out = freeze(tmp_path, BASE)
    replace_frozen(out, "9ZZZ/rcsb_entry.json", b"not json")
    caught = refuse(out)
    assert "not a JSON record" in caught.message


def test_a_frozen_record_that_is_not_a_json_object_is_refused(tmp_path):
    out = freeze(tmp_path, BASE)
    replace_frozen(out, "9ZZZ/rcsb_graphql.json", b"[]")
    caught = refuse(out)
    assert "the JSON record is not an object" in caught.message


def test_a_frozen_mmcif_that_cannot_be_read_is_refused(tmp_path):
    out = freeze(tmp_path, BASE)
    replace_frozen(out, "9ZZZ/9ZZZ.cif", b"data_9ZZZ\nunexpected value\n")
    caught = refuse(out)
    assert "not a readable mmCIF file" in caught.message


def test_a_frozen_mmcif_that_is_not_utf8_is_refused(tmp_path):
    out = freeze(tmp_path, BASE)
    replace_frozen(out, "9ZZZ/9ZZZ.cif", b"\xff\xfe\x00")
    caught = refuse(out)
    assert "not UTF-8" in caught.message


# --- an item that was never acquired -------------------------------------------------------------
def test_an_item_missing_from_the_acquisition_is_refused(tmp_path):
    out = freeze(tmp_path, BASE)
    caught = refuse(out, pdb="9ZZY")
    assert "does not contain 9ZZY:P00918" in caught.message
    assert caught.details == ["9ZZZ:P00918"]


def test_an_acquisition_directory_must_exist(tmp_path):
    caught = refuse(tmp_path / "missing")
    assert "not a directory" in "\n".join(caught.details)


def test_every_spec_is_frozen_as_its_own_item(tmp_path):
    specs: tuple[Spec, ...] = (spec(), spec(pdb_id="9ZZY", accession="P07751"))
    out = freeze(tmp_path, *specs)
    acquisition = open_acquisition(out)
    assert acquisition.items() == ["9ZZZ:P00918", "9ZZY:P07751"]
    assert acquisition.item("9ZZY", "P07751").mmcif.name == "9ZZY"

def test_an_item_lookup_with_unprintable_identifiers_is_refused(tmp_path):
    out = freeze(tmp_path, BASE)
    acquisition = open_acquisition(out)
    with pytest.raises(InputError) as caught:
        acquisition.item("9ZZZ", 10**5000)
    assert "does not contain 9ZZZ:<int outside printable range>" in caught.value.message
    assert caught.value.details == ["9ZZZ:P00918"]


@pytest.mark.parametrize("bad_directory", [None, 123, ["x"], b"bytes-dir", 2.5])
def test_open_acquisition_rejects_non_path_directories_as_input_errors(bad_directory):
    from rnp.errors import as_json_error

    with pytest.raises(InputError) as caught:
        open_acquisition(bad_directory)
    json.dumps(as_json_error(caught.value), ensure_ascii=False).encode("utf-8")


def test_open_acquisition_and_item_reject_lone_surrogates_with_utf8_errors(tmp_path):
    from rnp.errors import as_json_error

    out = freeze(tmp_path, BASE)
    for call in (
        lambda: open_acquisition("\ud800"),
        lambda: open_acquisition(out).item("9ZZZ", "\ud800"),
        lambda: open_acquisition(out).item("\ud800", "P00918"),
    ):
        with pytest.raises(InputError) as caught:
            call()
        json.dumps(as_json_error(caught.value), ensure_ascii=False).encode("utf-8")
