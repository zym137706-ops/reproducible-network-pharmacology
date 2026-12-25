"""A small mmCIF reader for the receptor checks (standard library only).

It reads the first data block of a file and keeps only the categories and tags the caller asks
for, so a large coordinate loop never has to be materialised as dictionaries. Values keep the
text of the file: ``?`` (unknown) and ``.`` (inapplicable) stay as they are and :func:`missing`
tells them apart from real values. Tag names are lower-cased, as mmCIF does not case-fold them.
"""

from __future__ import annotations

from collections.abc import Iterable, Iterator, Mapping
from dataclasses import dataclass, field

#: One lexical unit: the value without its quotes, the line it starts on, and whether it was
#: quoted. Only an unquoted word can be a tag or a reserved word; ``'_atom_site.id'`` is a value.
Token = tuple[str, int, bool]


class MmcifError(ValueError):
    """The text is not mmCIF that this reader can make sense of."""


def missing(value: str) -> bool:
    """True for the ``?`` and ``.`` values of mmCIF."""
    return value in ("?", ".")


def _line_tokens(line: str, line_number: int) -> Iterator[tuple[str, bool]]:
    """The values of one line as (value, quoted); a ``#`` starts a comment."""
    length = len(line)
    position = 0
    while position < length:
        char = line[position]
        if char.isspace():
            position += 1
        elif char == "#":
            return
        elif char in "\"'":
            quote = char
            cursor = position + 1
            while True:
                end = line.find(quote, cursor)
                if end < 0:
                    raise MmcifError(f"line {line_number}: quoted string does not end")
                if end + 1 == length or line[end + 1].isspace():
                    yield line[position + 1 : end], True
                    position = end + 1
                    break
                cursor = end + 1  # a quote inside the word; the string goes on
        else:
            end = position
            while end < length and not line[end].isspace():
                end += 1
            yield line[position:end], False
            position = end


def tokens(text: str) -> Iterator[Token]:
    """Yield every value of the file with the line it starts on and whether it was quoted."""
    lines = text.split("\n")
    total = len(lines)
    index = 0
    while index < total:
        line = lines[index].rstrip("\r")
        number = index + 1
        index += 1
        if line.startswith(";"):
            body = [line[1:]]
            while True:
                if index >= total:
                    raise MmcifError(f"line {number}: text field does not end")
                following = lines[index].rstrip("\r")
                index += 1
                if following.startswith(";"):
                    line = following[1:]
                    number = index
                    if line and not line[0].isspace() and line[0] != "#":
                        raise MmcifError(
                            f"line {number}: the ; that ends a text field is followed by {line!r}"
                        )
                    break
                body.append(following)
            yield "\n".join(body), number, True
        yield from ((token, number, quoted) for token, quoted in _line_tokens(line, number))


def _is_keyword(word: str) -> bool:
    """A reserved word that ends a loop: a data block, a save frame or ``stop_``/``global_``."""
    lower = word.lower()
    return lower.startswith("data_") or lower.startswith("save_") or lower in ("stop_", "global_")


def _starts_new_item(token: Token) -> bool:
    """True for a token that cannot be a loop value: a tag, ``loop_`` or a reserved word."""
    word, _, quoted = token
    return not quoted and (word.startswith("_") or word.lower() == "loop_" or _is_keyword(word))


@dataclass
class Loop:
    """One loop: the column names kept and, per row, their values in that order."""

    tags: list[str]
    rows: list[list[str]] = field(default_factory=list)

    def column(self, tag: str) -> int:
        """The position of a full tag name such as ``_atom_site.id``."""
        return self.tags.index(tag)


@dataclass
class Block:
    """The first data block: single items and loops, by category name without the underscore."""

    name: str
    items: dict[str, dict[str, str]] = field(default_factory=dict)
    loops: dict[str, Loop] = field(default_factory=dict)

    def has(self, category: str) -> bool:
        return category in self.items or category in self.loops

    def value(self, category: str, tag: str) -> str | None:
        """A single item, or None when the category is absent or was not asked for."""
        return self.items.get(category, {}).get(tag)

    def rows(self, category: str) -> list[dict[str, str]]:
        """The rows of a category as dictionaries keyed by tag without the category."""
        loop = self.loops.get(category)
        if loop is not None:
            names = [tag.split(".", 1)[1] for tag in loop.tags]
            return [dict(zip(names, row, strict=True)) for row in loop.rows]
        return [dict(self.items[category])] if category in self.items else []

    def columns(self, category: str, *tags: str) -> Iterable[tuple[str, ...]]:
        """Yield the wanted tags of every row of a loop, as tuples in the order asked for."""
        loop = self.loops[category]
        places = [loop.column(f"_{category}.{tag}") for tag in tags]
        return (tuple(row[place] for place in places) for row in loop.rows)


def read_mmcf(text: str, wanted: Mapping[str, Iterable[str]] | None = None) -> Block:
    """Parse the first data block.

    ``wanted`` maps category names to the tag names (both without the leading underscore and in
    lower case) to keep; a category that is not listed is read past and dropped.
    """
    keep = None if wanted is None else {name: set(tags) for name, tags in wanted.items()}
    stream = iter(tokens(text))
    held: Token | None = None

    def take() -> Token | None:
        nonlocal held
        if held is not None:
            token, held = held, None
            return token
        return next(stream, None)

    block: Block | None = None
    while True:
        token = take()
        if token is None:
            break
        value, number, quoted = token
        lower = value.lower()
        if not quoted and lower.startswith("data_"):
            if block is not None:
                break  # only the first data block is read
            block = Block(name=value[5:])
            continue
        if block is None:
            raise MmcifError(f"line {number}: a value before any data block: {value!r}")
        if not quoted and lower == "loop_":
            token = take()
            tags: list[str] = []
            while token is not None and not token[2] and token[0].startswith("_"):
                tags.append(token[0].lower())
                token = take()
            if not tags:
                raise MmcifError(f"line {number}: loop_ without column names")
            categories = {tag.split(".", 1)[0] for tag in tags if "." in tag}
            if len(categories) != 1 or any("." not in tag for tag in tags):
                raise MmcifError(f"line {number}: a loop must name exactly one category")
            category = next(iter(categories))[1:]
            if len(set(tags)) != len(tags):
                raise MmcifError(f"line {number}: loop _{category} names a column twice")
            if block.has(category):
                raise MmcifError(f"line {number}: category _{category} appears twice")
            places = []
            if keep is None:
                places = list(range(len(tags)))
            elif category in keep:
                places = [
                    position
                    for position, tag in enumerate(tags)
                    if tag.split(".", 1)[1] in keep[category]
                ]
            width = len(tags)
            values: list[str] = []
            count = 0
            while token is not None and not _starts_new_item(token):
                count += 1
                if places:
                    values.append(token[0])
                token = take()
            if count % width:
                raise MmcifError(
                    f"line {number}: loop _{category} has {count} values for {width} columns"
                )
            if places:
                loop = Loop([tags[position] for position in places])
                loop.rows = [
                    [values[offset + place] for place in places]
                    for offset in range(0, len(values), width)
                ]
                block.loops[category] = loop
            held = token
        elif not quoted and lower.startswith("_"):
            if "." not in lower:
                raise MmcifError(f"line {number}: {value!r} is not a tag name")
            category, tag = lower[1:].split(".", 1)
            token = take()
            if token is None or _starts_new_item(token):
                raise MmcifError(f"line {number}: {lower} has no value")
            if category in block.loops or tag in block.items.get(category, {}):
                raise MmcifError(f"line {number}: _{category}.{tag} is given twice")
            if keep is None or tag in keep.get(category, ()):
                block.items.setdefault(category, {})[tag] = token[0]
        elif quoted or not _is_keyword(value):
            raise MmcifError(f"line {number}: unexpected value {value!r}")
    if block is None:
        raise MmcifError("no data block")
    return block
