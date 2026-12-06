# SPDX-License-Identifier: MIT
"""Convert a flat, linear-static C3D8 Abaqus deck to an MFEM v2 CPU job."""

import argparse
from dataclasses import dataclass
import json
import math
from pathlib import Path
import re


OPTIONS = {
    "HEADING": (), "NODE": ("NSET",), "ELEMENT": ("TYPE", "ELSET"),
    "NSET": ("NSET",), "ELSET": ("ELSET",), "MATERIAL": ("NAME",),
    "ELASTIC": ("TYPE",), "SOLID SECTION": ("ELSET", "MATERIAL"),
    "STEP": ("NAME", "NLGEOM"), "STATIC": (), "BOUNDARY": ("TYPE",),
    "CLOAD": (), "END STEP": (),
}
STEP_KEYWORDS = {"STATIC", "BOUNDARY", "CLOAD", "END STEP"}


class DeckError(ValueError):
    pass


def fail(line, message):
    raise DeckError(f"Line {line}. {message}")


@dataclass
class Block:
    name: str
    line: int
    options: dict
    data: list

    def option(self, name):
        if name not in self.options:
            fail(self.line, f"*{self.name} requires the {name} option.")
        return self.options[name]

    def rows(self, minimum, maximum=None):
        for line, text in self.data:
            fields = [item.strip() for item in text.split(",")]
            while fields and not fields[-1]:
                fields.pop()
            if not minimum <= len(fields) <= (minimum if maximum is None else maximum):
                fail(line, f"Wrong number of fields for *{self.name}.")
            yield line, fields


def blocks(deck):
    current = None
    for line, raw in enumerate(deck.splitlines(), 1):
        text = raw.strip()
        if not text or text.startswith("**"):
            continue
        if not text.startswith("*"):
            if current is None:
                fail(line, "Data precedes the first Abaqus keyword.")
            current.data.append((line, text))
            continue
        if current is not None:
            yield current
        header, *parameters = text[1:].upper().split(",")
        name = " ".join(header.split())
        if name not in OPTIONS:
            fail(line, f"Unsupported Abaqus keyword *{name}.")
        options = {}
        for parameter in parameters:
            key, sep, value = (part.strip() for part in parameter.partition("="))
            if key not in OPTIONS[name]:
                fail(line, f"Unsupported *{name} option {key or '(blank)'}.")
            if not sep or not value or key in options:
                fail(line, f"Invalid or repeated *{name} option {key}.")
            options[key] = value
        current = Block(name, line, options, [])
    if current is not None:
        yield current


def integer(field, line):
    if not re.fullmatch(r"[0-9]{1,10}", field) or not 1 <= int(field) <= 2147483647:
        fail(line, f"Expected a positive integer label or DOF, got {field!r}.")
    return int(field)


def number(field, line):
    if not re.fullmatch(r"[+-]?(?:[0-9]+(?:\.[0-9]*)?|\.[0-9]+)(?:[EDed][+-]?[0-9]+)?", field):
        fail(line, f"Expected a finite real number, got {field!r}.")
    value = float(field.replace("D", "E").replace("d", "e"))
    if not math.isfinite(value):
        fail(line, f"Expected a finite real number, got {field!r}.")
    return value


def label(field, line):
    name = field.upper()
    if not re.fullmatch(r"[A-Z_][A-Z0-9_-]*", name):
        fail(line, f"Unsupported Abaqus name {field!r}.")
    return name


def members(sets, name, line, kind):
    if name not in sets or not sets[name]:
        fail(line, f"Unknown or empty {kind} set {name}.")
    return sets[name]


def nodal_rows(rows, nodes, sets, boundary):
    result = {}
    for line, fields, in_step in rows:
        target = fields[0]
        if target and target[0].isdigit():
            ids = [integer(target, line)]
        else:
            ids = members(sets, label(target, line), line, "node")
        first = integer(fields[1], line)
        if boundary:
            last = integer(fields[2], line) if len(fields) > 2 and fields[2] else first
            value = number(fields[3], line) if len(fields) > 3 else 0.
            if not in_step and value != 0.:
                fail(line, "Model-level *BOUNDARY supports only zero displacement.")
        else:
            last = first
            value = number(fields[2], line)
        if not 1 <= first <= last <= 3:
            fail(line, "Only translational DOFs 1 through 3 are supported.")
        for node in ids:
            if node not in nodes:
                fail(line, f"Unknown node label {node}.")
            for dof in range(first, last + 1):
                key = (node, dof)
                if key in result:
                    fail(line, f"Repeated {'boundary' if boundary else 'load'} for node {node} DOF {dof}.")
                result[key] = value
    return result


def import_deck(deck):
    """Return the native job. The deck must already use consistent mm, N and MPa."""
    nodes, elements, node_sets, element_sets = {}, {}, {}, {}
    materials, sections = {}, []
    boundaries, loads = [], []
    phase, previous = "model", None
    static = False
    for block in blocks(deck):
        name, line = block.name, block.line
        if phase == "done" or (phase == "step" and name not in STEP_KEYWORDS):
            fail(line, f"*{name} is outside its supported model or step scope.")
        if phase == "step" and not static and name != "STATIC":
            fail(line, "*STATIC must immediately follow *STEP.")
        if name == "HEADING":
            pass
        elif name in ("NODE", "ELEMENT"):
            element = name == "ELEMENT"
            if element and block.option("TYPE") != "C3D8":
                fail(line, f"Unsupported element type {block.option('TYPE')}. Only C3D8 is supported.")
            table, sets, key = (elements, element_sets, "ELSET") if element else (nodes, node_sets, "NSET")
            group = sets.setdefault(label(block.options[key], line), {}) if key in block.options else None
            for row, fields in block.rows(9 if element else 4):
                identifier = integer(fields[0], row)
                if identifier in table:
                    fail(row, f"Duplicate {name.lower()} label {identifier}.")
                if element:
                    connectivity = [integer(value, row) for value in fields[1:]]
                    if len(set(connectivity)) != 8:
                        fail(row, f"Element {identifier} repeats a node.")
                    table[identifier] = (row, connectivity)
                else:
                    table[identifier] = [number(value, row) for value in fields[1:]]
                if group is not None:
                    group.setdefault(identifier, row)
        elif name in ("NSET", "ELSET"):
            sets = node_sets if name == "NSET" else element_sets
            group = sets.setdefault(label(block.option(name), line), {})
            for row, fields in block.rows(1, 16):
                for field in fields:
                    group.setdefault(integer(field, row), row)
        elif name == "MATERIAL":
            material = label(block.option("NAME"), line)
            if material in materials:
                fail(line, f"Duplicate material {material}.")
            materials[material] = None
            list(block.rows(0))
        elif name == "ELASTIC":
            if previous != "MATERIAL" or block.options.get("TYPE", "ISOTROPIC") != "ISOTROPIC":
                fail(line, "Only one isotropic *ELASTIC block after each *MATERIAL is supported.")
            rows = list(block.rows(2))
            if len(rows) != 1:
                fail(line, "*ELASTIC requires one Young's modulus and Poisson ratio row.")
            row, fields = rows[0]
            young, poisson = (number(field, row) for field in fields)
            if young <= 0. or not -1. < poisson < .5:
                fail(row, "*ELASTIC requires positive Young's modulus and -1 < Poisson ratio < 0.5.")
            materials[material] = {"young_modulus": young, "poisson_ratio": poisson}
        elif name == "SOLID SECTION":
            sections.append((line, label(block.option("ELSET"), line), label(block.option("MATERIAL"), line)))
            list(block.rows(0))
        elif name == "STEP":
            if block.options.get("NLGEOM", "NO") != "NO":
                fail(line, "Only NLGEOM=NO is supported.")
            step_name = label(block.options.get("NAME", "STEP-1"), line)
            phase = "step"
            list(block.rows(0))
        elif name == "STATIC":
            if phase != "step" or static:
                fail(line, "Expected exactly one *STATIC inside *STEP.")
            rows = list(block.rows(0, 4))
            if len(rows) > 1:
                fail(line, "*STATIC accepts at most one time-control row.")
            for row, fields in rows:
                if any(number(value, row) < 0. for value in fields if value):
                    fail(row, "*STATIC time controls must be nonnegative.")
            static = True
        elif name == "BOUNDARY":
            if block.options.get("TYPE", "DISPLACEMENT") != "DISPLACEMENT":
                fail(line, "Only *BOUNDARY, TYPE=DISPLACEMENT is supported.")
            boundaries.extend((row, fields, phase == "step") for row, fields in block.rows(2, 4))
        elif name == "CLOAD":
            if phase != "step":
                fail(line, "*CLOAD requires the linear static step.")
            loads.extend((row, fields, True) for row, fields in block.rows(3))
        elif name == "END STEP":
            if phase != "step":
                fail(line, "*END STEP requires a preceding *STEP.")
            phase = "done"
            list(block.rows(0))
        previous = name

    if phase != "done":
        raise DeckError("Expected one complete *STEP / *STATIC / *END STEP.")
    if not nodes or not elements or not sections:
        raise DeckError("Expected nodes, C3D8 elements and solid sections.")
    for sets, table, kind in ((node_sets, nodes, "node"), (element_sets, elements, "element")):
        for group, ids in sets.items():
            for identifier, row in ids.items():
                if identifier not in table:
                    fail(row, f"Unknown {kind} label {identifier} in set {group}.")
    for material, properties in materials.items():
        if properties is None:
            raise DeckError(f"Material {material} has no isotropic *ELASTIC definition.")

    assignment, region_materials, section_info = {}, [], []
    for region, (line, group, material) in enumerate(sections, 1):
        if material not in materials:
            fail(line, f"Unknown material {material}.")
        for element in members(element_sets, group, line, "element"):
            if element in assignment:
                fail(line, f"Element {element} has multiple *SOLID SECTION assignments.")
            assignment[element] = region
        region_materials.append({"region": region, **materials[material]})
        section_info.append({"region": region, "element_set": group, "material": material})

    index = {node: i for i, node in enumerate(nodes)}
    native_elements, used_nodes = [], set()
    for element, (row, connectivity) in elements.items():
        if element not in assignment:
            fail(row, f"Element {element} has no *SOLID SECTION assignment.")
        for node in connectivity:
            if node not in nodes:
                fail(row, f"Element {element} uses unknown node label {node}.")
        used_nodes.update(connectivity)
        native_elements.append({"type": "hex8", "nodes": [index[node] for node in connectivity],
                                "region": assignment[element]})
    if set(nodes) != used_nodes:
        raise DeckError(f"Orphan node label {next(node for node in nodes if node not in used_nodes)}.")

    def native_rows(entries, boundary):
        return [{"node": index[node], "component": dof - 1, "value": value}
                for (node, dof), value in nodal_rows(entries, nodes, node_sets, boundary).items()]

    return {
        "schema_version": 2, "units": "mm_N_MPa", "analysis": "linear_elastic", "device": "cpu",
        "nodes": list(nodes.values()), "node_ids": list(nodes), "elements": native_elements,
        "region_materials": region_materials, "dirichlet": native_rows(boundaries, True),
        "loads": native_rows(loads, False),
        "abaqus": {"step": step_name, "element_ids": list(elements), "sections": section_info,
                   "element_sets": {name: list(ids) for name, ids in element_sets.items()},
                   "node_sets": {name: list(ids) for name, ids in node_sets.items()}},
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("deck", type=Path)
    args = parser.parse_args()
    try:
        job = import_deck(args.deck.read_text(encoding="utf-8-sig"))
    except (OSError, UnicodeError, DeckError) as error:
        parser.exit(1, f"{args.deck}. {error}\n")
    print(json.dumps(job, indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
