"""Writes puzzles.js from reactions.py, questions.py, synthesis.py and learn.py.

Needs rdkit, numpy and py2opsin (which needs Java), but not Manim.

Run: python export_puzzles.py path/to/visualchem/src puzzles.js

It stops with an error if any reaction gives products other than the ones written by hand, gains
or loses charge, or puts too many electrons around an atom.
Multiple-choice problems are checked too: see "Questions" below.
"""
import hashlib
import json
import math
import re
import sys
import types
import warnings
from pathlib import Path

import numpy as np
from py2opsin import py2opsin

sys.path.insert(0, sys.argv[1])


class _NoManim(types.ModuleType):
    """visualchem's drawing code arranges labels and lone pairs without ever calling Manim."""

    def __getattr__(self, name):
        if name.startswith("__"):
            raise AttributeError(name)
        return type(name, (), {})


manim, fonts = _NoManim("manim"), types.ModuleType("manimpango")
manim.UP = np.array([0, 1.0, 0])
manim.DOWN = -manim.UP
manim.smooth = manim.linear = lambda t: t
fonts.list_fonts = lambda: []
sys.modules["manim"], sys.modules["manimpango"] = manim, fonts

from rdkit import Chem  # noqa: E402
from rdkit.Chem import AllChem, rdFMCS  # noqa: E402
from rdkit.Geometry import Point2D  # noqa: E402
from visualchem import Reaction, layout  # noqa: E402
from visualchem.drawing import Mechanism  # noqa: E402

from alkanes import ALKANES  # noqa: E402
from basics import BASICS  # noqa: E402
from facts import check_fact  # noqa: E402
from figures import Chair, Drawn, Figure  # noqa: E402
from learn import NAMING, REAGENTS  # noqa: E402
from questions import QUESTIONS  # noqa: E402
from reactions import CHAPTERS, EQUIVALENT, PROBLEMS  # noqa: E402
from rules import RULES  # noqa: E402
from shapes import judge_atoms, judge_chair, judge_turns  # noqa: E402
from stereochemistry import STEREO  # noqa: E402
from synthesis import SYNTHESIS  # noqa: E402


def num(value):
    return round(float(value), 3) + 0.0


def name(key):
    return f"{key[0]}-{key[1]}"


# Checking


def flat(smiles):
    return Chem.MolToSmiles(Chem.MolFromSmiles(smiles), isomericSmiles=False)


def check(puzzle, reaction, states):
    where = puzzle["id"]
    look = same if "@" in "".join(puzzle["makes"]) else flat  # wedges count if any are written
    made, wanted = sorted(map(look, reaction.products)), sorted(map(look, puzzle["makes"]))
    assert made == wanted, f"{where}: makes {made}, but reactions.py says {wanted}"
    for n, state in enumerate(states):
        assert sum(state.charges) == sum(states[0].charges), f"{where}: charge changes at step {n}"
        for i, atom in enumerate(state.atoms):
            limit = {"H": 2, "B": 8, "C": 8, "N": 8, "O": 8, "F": 8, "Cl": 8, "Br": 8, "I": 8}
            count = state.electrons_around(i)
            assert count <= limit.get(atom.symbol, 99), f"{where}: {atom.name} has {count} electrons"
            if atom.symbol in ("C", "N", "O") and count < 8:
                assert atom.symbol == "C" and state.charges[i] == 1, f"{where}: {atom.name} lacks an octet"


# Equivalent atoms


def symmetries(state):
    """Every way to relabel the atoms that leaves the molecules looking the same.

    A hydrogen that is drawn counts the same as one that is not, so two waters are equivalent
    even if only one has its hydrogen written out. Its place in the relabelling is then None.
    """
    heavy = [i for i, atom in enumerate(state.atoms) if atom.symbol != "H" or not state.neighbours(i)]
    drawn = {i: [n for n in state.neighbours(i) if n not in heavy] for i in heavy}
    look = {
        i: (state.atoms[i].symbol, state.charges[i], len(state.pairs_on(i)),
            state.atoms[i].hydrogens + len(drawn[i]))
        for i in heavy
    }
    order = {}
    for (a, b), kind in state.bonds.items():
        order[a, b] = order[b, a] = kind
    found = []

    def grow(done):
        if len(done) == len(heavy):
            whole = dict(done)
            for i in heavy:
                spots = drawn[done[i]] + [None] * len(drawn[i])
                whole.update(zip(drawn[i], spots))
            found.append(whole)
            return
        i = heavy[len(done)]
        for j in heavy:
            if j not in done.values() and look[i] == look[j]:
                if all(order.get((i, k)) == order.get((j, done[k])) for k in done):
                    grow({**done, i: j})

    grow({})
    return found


# Placing


def size_on_phone(poses):
    """How many pixels a bond length gets on a small phone."""
    xy = np.concatenate([p[:, :2] for p in poses])
    wide, tall = xy.max(axis=0) - xy.min(axis=0)
    return min(370 / (wide + 1.3), 400 / (tall + 1.2))


def pack(poses, states, steps):
    """Stack the molecules that are only waiting or finished above or below the busy ones."""
    packed, last = [], {}
    for n, (pose, state) in enumerate(zip(poses, states)):
        groups = state.fragments()
        step = steps[min(n, len(steps) - 1)]
        busy = {a for arrow in step.arrows for a in (*arrow.source, *arrow.target)}
        core = [i for g in groups if busy & set(g) for i in g]
        pose = pose.copy()
        rows = {1: [], -1: []}
        for g in groups:
            if busy & set(g):
                continue
            # Wait on the side where it will be needed, or stay on the side it was.
            soon = next((poses[m] for m in range(n + 1, len(steps))
                         if any(a in g for arrow in steps[m].arrows for a in (*arrow.source, *arrow.target))), None)
            if soon is not None:
                gap = soon[g, 1].mean() - soon[[i for i in range(len(soon)) if i not in g], 1].mean()
            else:
                gap = last.get(g[0], -1)
            rows[1 if gap > 0.3 else -1].append(g)
        low, high = pose[core].min(axis=0), pose[core].max(axis=0)
        for side, row in rows.items():
            row.sort(key=lambda g: pose[g, 0].mean())
            widths = [np.ptp(pose[g, 0]) for g in row]
            x = (low[0] + high[0]) / 2 - (sum(widths) + 1.8 * (len(row) - 1)) / 2
            for g, width in zip(row, widths):
                pose[g, 0] += x - pose[g, 0].min()
                pose[g, 1] += high[1] + 1.3 - pose[g, 1].min() if side > 0 else low[1] - 1.3 - pose[g, 1].max()
                x += width + 1.8
        middle = (pose.max(axis=0) + pose.min(axis=0)) / 2
        pose -= middle * [1, 1, 0]
        last = {i: pose[i, 1] - pose[core, 1].mean() for i in range(len(pose))}
        packed.append(pose)
    return packed


def fit(poses, states, steps):
    """Turn the drawing a quarter, or stack its molecules, if that makes it clearly bigger on a phone."""
    choices = []
    for angle in (0, math.pi / 2, -math.pi / 2):
        turn = np.array([[math.cos(angle), math.sin(angle), 0], [-math.sin(angle), math.cos(angle), 0], [0, 0, 1]])
        turned = [p @ turn for p in poses]
        choices += [turned, pack(turned, states, steps)]

    def size(choice):  # counting the way the atoms travel
        frames = [layout.Motion(s, p, q).at(t) for s, p, q in zip(states[1:], choice, choice[1:]) for t in (0.25, 0.5, 0.75)]
        return size_on_phone([*choice, *frames])

    best = max(choices, key=size)
    return best if size(best) > 1.15 * size(poses) else poses


# Exporting


def arrow_data(arrow):
    bond = arrow.new_bond()
    return dict(source=list(arrow.source), target=list(arrow.target), pair=arrow.pair,
                bond=list(bond) if bond else None)


def build(puzzle, steps):
    reaction = Reaction(*puzzle["reactants"], title=puzzle["title"], show_h=puzzle.get("show_h"))
    for caption, arrows in steps:
        reaction.step(caption)
        for start, end in arrows:
            reaction.arrow(start, end)
    return reaction


def export(puzzle):
    reaction = build(puzzle, puzzle["steps"])
    check(puzzle, reaction, reaction.states)
    if "poses" in puzzle:
        poses = [np.array([[x, y, 0.0] for x, y in pose]) for pose in puzzle["poses"]]
    else:
        poses = fit(reaction.positions(), *reaction._solve())
    reaction.positions = lambda: poses
    drawing = Mechanism(reaction, lone_pairs="all", carbons=puzzle.get("carbons", "ends"))
    states = []
    for state, look, where, wedges in zip(drawing.states, drawing.dressing, drawing.positions, drawing.wedges):
        states.append(dict(
            at=[[num(v) for v in p] for p in where],
            bonds={name(b): [order, int(drawing._crowded_side(*b, state, where))]
                   for b, order in state.bonds.items()},
            pairs={str(p): [a, num(look.pair_angle[p])] for p, a in state.lone_pairs.items()},
            charges={str(a): [q, num(look.charge_angle[a])] for a, q in enumerate(state.shown_charges) if q},
            side={str(a): [round(float(v)) for v in way] for a, way in look.h_side.items()},
            wedges={name(b): way for b, way in wedges.items()},
        ))
    steps = []
    for n, step in enumerate(drawing.steps):
        arrows = [arrow_data(a) for a in step.arrows]
        alts = []
        for at, note, other in puzzle.get("also", []):
            if at == n + 1:
                variant = build(puzzle, [*puzzle["steps"][:n], (None, other)])
                variant.products  # raises an error if the arrows are not possible chemistry
                alts.append(dict(arrows=[arrow_data(a) for a in variant._solve()[1][n].arrows], note=note))
        seen = [{(tuple(sorted(a["source"])), tuple(sorted(a["target"]))) for a in s}
                for s in [arrows, *(alt["arrows"] for alt in alts)]]
        for swap in symmetries(drawing.states[n]):
            for base in [arrows, *(alt["arrows"] for alt in alts if alt["note"] != EQUIVALENT)]:
                image = [{**a, "pair": None, **{k: a[k] and [swap[i] for i in a[k]] for k in ("source", "target", "bond")}}
                         for a in base]
                if any(None in a[k] for a in image for k in ("source", "target")):
                    continue
                key = {(tuple(sorted(a["source"])), tuple(sorted(a["target"]))) for a in image}
                if key not in seen:
                    seen.append(key)
                    alts.append(dict(arrows=image, note=EQUIVALENT))
        steps.append(dict(
            caption=step.caption, end=states[n + 1], arrows=arrows, alts=alts,
            ask=puzzle["ask"][n] if "ask" in puzzle else None,
            path=[[[num(v) for v in p[:2]] for p in drawing.motions[n].at(t / 16)] for t in range(17)],
        ))
    molecules = sorted(drawing.states[0].fragments(), key=min)
    assert len(molecules) == len(puzzle["reactants"]), f"{puzzle['id']}: one SMILES per molecule, please"
    enter = {str(a): step for m, step in puzzle.get("enter", {}).items() for a in molecules[m - 1]}
    print(f"{puzzle['id']:15} {size_on_phone(poses):4.0f} px   other answers {[len(s['alts']) for s in steps]}")
    return dict(
        kind="mechanism", enter=enter, start=states[0], steps=steps,
        atoms=[dict(s=a.symbol, label=a.label if i in drawing.labelled else None, beside=drawing.beside[i])
               for i, a in enumerate(drawing.states[0].atoms)],
        reagents=puzzle.get("reagents"), **{k: puzzle[k] for k in ("chapter", "id", "title", "task", "result")},
    )


# Questions


def same(smiles):
    return Chem.CanonSmiles(smiles)


def unmarked(smiles):
    """Without the :1 that marks an atom."""
    return re.sub(r":1\]", "]", smiles) if isinstance(smiles, str) else smiles


def label_of(smiles):
    """R, S, E, Z, cis or trans, worked out from the structure."""
    mol = Chem.MolFromSmiles(smiles.smiles if isinstance(smiles, Figure) else smiles)
    Chem.rdCIPLabeler.AssignCIPLabels(mol)
    centres = [a for a in mol.GetAtoms() if a.HasProp("_CIPCode")]
    double = [b.GetProp("_CIPCode") for b in mol.GetBonds() if b.HasProp("_CIPCode")]
    if double:
        return {*double, *({"cis"} if double == ["Z"] else {"trans"})}
    found = {a.GetProp("_CIPCode") for a in centres}
    found = found if len(found) == 1 else set()
    if len(centres) == 2 and all(a.IsInRing() for a in centres):
        solid = Chem.AddHs(mol)
        assert AllChem.EmbedMolecule(solid, randomSeed=7) == 0
        xyz = solid.GetConformer().GetPositions()
        ring = xyz[list(next(r for r in mol.GetRingInfo().AtomRings() if centres[0].GetIdx() in r))]
        up = np.linalg.svd(ring - ring.mean(axis=0))[2][2]
        # Compare each group with the hydrogen on its own carbon, so that a tilted ring doesn't matter.
        sides = []
        for a in centres:
            group = next(n for n in a.GetNeighbors() if not n.IsInRing())
            h = next(n for n in solid.GetAtomWithIdx(a.GetIdx()).GetNeighbors() if n.GetSymbol() == "H")
            sides.append(np.dot(xyz[group.GetIdx()] - xyz[h.GetIdx()], up) > 0)
        found = found | {"cis" if sides[0] == sides[1] else "trans"}
    return found


def laid_out(smiles, like=None):
    """The molecule with flat positions. ``like`` is one already laid out, to lie the same way as."""
    if isinstance(smiles, Drawn):
        return redrawn(smiles)
    if "." in smiles:  # side by side, in the order they are written
        whole, edge = None, 0
        for part in map(laid_out, smiles.split(".")):
            shape = part.GetConformer()
            xy = shape.GetPositions()
            for i, (x, y, _) in enumerate(xy):
                shape.SetAtomPosition(i, (x - xy[:, 0].min() + edge, y - (xy[:, 1].min() + xy[:, 1].max()) / 2, 0))
            edge += np.ptp(xy[:, 0]) + 3
            whole = part if whole is None else Chem.CombineMols(whole, part)
        return whole
    mol = Chem.MolFromSmiles(smiles)
    # Only rings and stereocenters are hard to compare when they are turned.
    if like is not None and (like.GetRingInfo().NumRings() or Chem.FindMolChiralCenters(like)):
        shared = rdFMCS.FindMCS([like, mol], bondCompare=rdFMCS.BondCompare.CompareAny, ringMatchesRingOnly=True,
                                completeRingsOnly=True).smartsString
        core = Chem.MolFromSmarts(shared) if shared else None
        if core and core.GetNumAtoms() > 2:
            pairs = [list(zip(a, b)) for a in like.GetSubstructMatches(core, uniquify=False)
                     for b in mol.GetSubstructMatches(core, uniquify=False)
                     if not any(bond.GetBondTypeAsDouble() == 3 for i in b for bond in mol.GetAtomWithIdx(i).GetBonds())]

            def agree(pair):  # how many atoms carry the same number of groups
                return sum(like.GetAtomWithIdx(a).GetDegree() == mol.GetAtomWithIdx(b).GetDegree() for a, b in pair)

            def shape(m, i):  # a carbon with four groups has different angles from one with three
                return m.GetAtomWithIdx(i).GetDegree() == 4

            pairs = [p for p in pairs if all(shape(like, a) == shape(mol, b) for a, b in p)]
            for pair in sorted(pairs, key=agree, reverse=True)[:1]:
                at = like.GetConformer().GetPositions()
                AllChem.Compute2DCoords(mol, coordMap={b: Point2D(*at[a][:2]) for a, b in pair}, canonOrient=False)
                xy = mol.GetConformer().GetPositions()
                gaps = [np.linalg.norm(xy[i] - xy[j]) for i in range(len(xy)) for j in range(i)]
                kept = Chem.MolFromMolBlock(Chem.MolToMolBlock(mol))
                if min(gaps) > 1 and Chem.MolToSmiles(kept) == same(smiles):
                    return mol
        mol = Chem.MolFromSmiles(smiles)
    AllChem.Compute2DCoords(mol)
    xy = mol.GetConformer().GetPositions()
    if len(xy) > 2 and np.ptp(xy[:, 1]) > np.ptp(xy[:, 0]):  # lying down fits a phone better
        for i, (x, y, _) in enumerate(xy):
            mol.GetConformer().SetAtomPosition(i, (-y, x, 0))
    return mol


def redrawn(drawn):
    """The molecule turned on the page, turned over, or bent around a bond. Its wedges follow later."""
    reader = Chem.SmilesParserParams()
    reader.removeHs = not drawn.hydrogens
    mol = Chem.MolFromSmiles(drawn.smiles, reader)
    AllChem.Compute2DCoords(mol)
    shape = mol.GetConformer()
    if drawn.bend:
        first, a, b, last = drawn.bend
        moving, look = {b}, [b]  # everything on the far side of the bond
        while look:
            for n in mol.GetAtomWithIdx(look.pop()).GetNeighbors():
                if n.GetIdx() not in moving | {a}:
                    moving.add(n.GetIdx())
                    look.append(n.GetIdx())
        xy = shape.GetPositions()[:, :2]
        along = (xy[b] - xy[a]) / np.linalg.norm(xy[b] - xy[a])
        for i in moving:
            step = xy[i] - xy[a]
            x, y = xy[a] + 2 * np.dot(step, along) * along - step
            shape.SetAtomPosition(i, (x, y, 0))
    angle = math.radians(drawn.turn)
    for i, (x, y, _) in enumerate(shape.GetPositions()):
        x = -x if drawn.over else x
        shape.SetAtomPosition(i, (x * math.cos(angle) - y * math.sin(angle), x * math.sin(angle) + y * math.cos(angle), 0))
    return mol


def picture(smiles, like=None):
    """A still drawing of one molecule, in the form the page uses for the start of a mechanism."""
    if isinstance(smiles, Figure) and not isinstance(smiles, Drawn):
        return smiles.picture()
    if isinstance(smiles, Drawn):
        return drawing_of(redrawn(smiles), smiles.smiles, None)
    marked = next((a.GetIdx() for a in Chem.MolFromSmiles(smiles).GetAtoms() if a.GetAtomMapNum()), None)
    smiles = unmarked(smiles)
    return drawing_of(laid_out(smiles, like), smiles, marked)


def wedges_of(mol):
    """Put each wedge where a chemist would: on a hydrogen that is drawn, then on O, N or a halogen, then on a short branch.

    Gives {"3-5": 1} for a wedge that is narrow at atom 3, or -1 for a dash.
    """
    centres = [a.GetIdx() for a in mol.GetAtoms() if a.GetChiralTag() != Chem.ChiralType.CHI_UNSPECIFIED]

    def rank(bond, i):
        other = bond.GetOtherAtom(mol.GetAtomWithIdx(i))
        return (bond.IsInRing(), other.GetIdx() in centres, bond.GetBondTypeAsDouble() > 1, other.GetSymbol() != "H",
                other.GetSymbol() == "C", other.GetDegree(), other.GetIdx())

    chosen = {}
    for i in centres:
        bond = min((b for b in mol.GetAtomWithIdx(i).GetBonds() if b.GetIdx() not in chosen), key=lambda b: rank(b, i))
        chosen[bond.GetIdx()] = i
    # RDKit works out the direction, but only for a bond that begins at its stereocenter. So hand it such a copy.
    copy = Chem.RWMol()
    for atom in mol.GetAtoms():
        copy.AddAtom(atom)
    for bond in mol.GetBonds():
        start = chosen.get(bond.GetIdx(), bond.GetBeginAtomIdx())
        copy.AddBond(start, bond.GetOtherAtomIdx(start), bond.GetBondType())
    copy.AddConformer(mol.GetConformer())
    found = {}
    for number, i in chosen.items():
        bond = copy.GetBondWithIdx(number)
        Chem.WedgeBond(bond, i, copy.GetConformer())
        found[f"{i}-{bond.GetEndAtomIdx()}"] = {Chem.BondDir.BEGINWEDGE: 1, Chem.BondDir.BEGINDASH: -1}[bond.GetBondDir()]
    return found


def drawing_of(mol, smiles, marked):
    Chem.Kekulize(mol, clearAromaticFlags=True)
    xy = mol.GetConformer().GetPositions()[:, :2] / 1.5
    centre = xy.mean(axis=0)
    lone_carbon = sum(a.GetSymbol() == "C" for a in mol.GetAtoms()) == 1
    atoms, bonds, charges, side, wedges = [], {}, {}, {}, wedges_of(mol)
    for i, atom in enumerate(mol.GetAtoms()):
        near = [xy[n.GetIdx()] - xy[i] for n in atom.GetNeighbors()]
        symbol, h = atom.GetSymbol(), atom.GetTotalNumHs()
        shown = symbol != "C" or lone_carbon
        beside = ["H", str(h) if h > 1 else ""] if shown and h else ["", ""]
        atoms.append(dict(s=symbol, label=symbol if shown else None, beside=beside))
        pull = sum(near) if near else np.array([1.0, 0])
        if shown and h:
            side[str(i)] = [0, -1 if pull[1] > 0 else 1] if len(near) > 1 else [-1 if pull[0] > 0.05 else 1, 0]
        if atom.GetFormalCharge():
            # As far as it gets from the bonds and from the letters beside the atom
            taken = [n * k for n in near for k in (0.4, 0.7, 1)]
            taken += [np.array(side[str(i)]) * k for k in (0.35, 0.55, 0.75)] if str(i) in side else []
            best = max((math.radians(d) for d in range(45, 405, 15)),
                       key=lambda t: round(min(np.linalg.norm(0.48 * np.array([math.cos(t), math.sin(t)]) - n) for n in taken or [np.zeros(2)]), 3))
            charges[str(i)] = [atom.GetFormalCharge(), num(best)]
    for bond in mol.GetBonds():
        a, b = bond.GetBeginAtomIdx(), bond.GetEndAtomIdx()
        along = xy[b] - xy[a]
        ring = next((r for r in mol.GetRingInfo().AtomRings() if a in r and b in r), None)
        if ring:
            towards = xy[list(ring)].mean(axis=0) - xy[a]
        else:
            others = [n.GetIdx() for x in (a, b) for n in mol.GetAtomWithIdx(x).GetNeighbors() if n.GetIdx() not in (a, b)]
            towards = sum((xy[n] - xy[a] for n in others), np.zeros(2)) if others else centre - xy[a]
        crowded = 1 if along[0] * towards[1] - along[1] * towards[0] >= -1e-6 else -1
        bonds[f"{a}-{b}"] = [bond.GetBondTypeAsDouble(), crowded]
    drawn = dict(atoms=atoms, enter={}, mark=marked, start=dict(
        at=[[num(x), num(y), 0] for x, y in xy], bonds=bonds, pairs={}, charges=charges, side=side, wedges=wedges))
    assert read_back(drawn) == same(smiles), f"{smiles} is drawn as {read_back(drawn)}"
    return drawn


def read_back(drawn):
    """The SMILES of a finished drawing, read only from what the page is given."""
    start, mol = drawn["start"], Chem.RWMol()
    conformer = Chem.Conformer(len(drawn["atoms"]))
    for i, (atom, (x, y, _)) in enumerate(zip(drawn["atoms"], start["at"])):
        new = Chem.Atom(atom["s"])
        new.SetFormalCharge(start["charges"].get(str(i), [0])[0])
        if atom["label"]:
            new.SetNumExplicitHs(int(atom["beside"][1] or 1) if atom["beside"][0] else 0)
            new.SetNoImplicit(True)
        mol.AddAtom(new)
        conformer.SetAtomPosition(i, (x * 1.5, y * 1.5, 0))
    for key, (order, _) in start["bonds"].items():
        if key not in start["wedges"]:
            key = "-".join(reversed(key.split("-")))
        mol.AddBond(*map(int, key.split("-")), Chem.BondType.values[int(order)])
        if key in start["wedges"]:
            way = Chem.BondDir.BEGINWEDGE if start["wedges"][key] > 0 else Chem.BondDir.BEGINDASH
            mol.GetBondWithIdx(mol.GetNumBonds() - 1).SetBondDir(way)
    mol.AddConformer(conformer)
    Chem.SanitizeMol(mol)
    Chem.AssignChiralTypesFromBondDirs(mol)
    Chem.DetectBondStereochemistry(mol)
    Chem.AssignStereochemistry(mol, cleanIt=True, force=True)
    return same(Chem.MolToSmiles(mol))


def check_spots(where, part):
    """Questions answered on the drawing: every place that can be tapped gets a verdict, worked out from the structure."""
    if "turn" in part:
        _, verdicts = judge_turns(part["turn"], part["every"])
        wanted = part["right"]
        assert verdicts[part["start"]], f"{where}: it starts at the answer"
    elif isinstance(part["tap"], Chair):
        verdicts, wanted = judge_chair(part["tap"], part["every"]), part["right"]
    else:
        verdicts = judge_atoms(part["tap"], part["every"])
        wanted = [a.GetIdx() for a in Chem.MolFromSmiles(part["tap"]).GetAtoms() if a.GetAtomMapNum()]
    found = [spot for spot, why in verdicts.items() if why is None]
    assert sorted(found) == sorted(wanted) and found, f"{where}: the right places are {found}, not {wanted}"


def export_spots(part):
    if "turn" in part:
        energies, verdicts = judge_turns(part["turn"], part["every"])
        return dict(turn=dict(newman=part["turn"].picture()["newman"], start=part["start"], energy=energies,
                              goal=[t for t, why in verdicts.items() if why is None], why=verdicts))
    if isinstance(part["tap"], Chair):
        drawn, verdicts = picture(part["tap"]), judge_chair(part["tap"], part["every"])
        spots, noun = {s: drawn["spots"][2 * (s[0] - 1) + (s[1] == "down")] for s in verdicts}, "Bond"
    else:
        drawn, verdicts = picture(re.sub(r":1\]", "]", part["tap"])), judge_atoms(part["tap"], part["every"])
        spots, noun = {i: drawn["start"]["at"][i][:2] for i in verdicts}, "Carbon"
    return dict(tap=dict(mol=drawn, spots=list(spots.values()), right=[n for n, s in enumerate(spots) if verdicts[s] is None],
                         why=[verdicts[s] for s in spots], one=part.get("one", False), noun=noun))


def check_part(where, part):
    if "tap" in part or "turn" in part:
        return check_spots(where, part)
    right = [c for c, why in part["choices"] if why is None]
    assert len(right) == 1, f"{where}: {len(right)} right answers"
    names = [same(c) if part.get("drawn") and isinstance(c, str) else c for c, _ in part["choices"]]
    assert len(set(names)) == len(names) > 1, f"{where}: choices repeat, or there are too few"
    for smiles, wanted in part.get("labels", {}).items():
        assert wanted in label_of(smiles), f"{where}: {smiles} is {label_of(smiles)}, not {wanted}"
    if "proof" in part:
        reactants, steps = part["proof"]
        wanted = part.get("answer") or (right[0] if part.get("drawn") else part["to"])
        made = build(dict(reactants=reactants, title=where), [("", arrows) for arrows in steps]).products
        exact = any("@" in r for r in reactants)
        look = same if exact else flat
        assert set(map(look, wanted.split("."))) <= set(map(look, made)), f"{where}: visualchem makes {made}, not {wanted}"
    if "rule" in part:
        check_rule(where, part["show"][0], part["rule"], part.get("answer") or (right[0] if part.get("drawn") else part["to"]))
    if "fact" in part:
        try:
            check_fact(part, right[0])
        except AssertionError as problem:
            raise AssertionError(f"{where}: {problem}") from None
    return "proof" in part


def check_rule(where, start, names, product):
    """Stop unless the rule turns the starting material into the product, wedges aside."""
    found = {flat(start)}
    for name in names.split(", then "):
        rule, made = AllChem.ReactionFromSmarts(RULES[name]), set()
        for smiles in found:
            for results in rule.RunReactants([Chem.MolFromSmiles(smiles)]):
                for mol in results:
                    Chem.SanitizeMol(mol)
                made.add(".".join(Chem.MolToSmiles(m) for m in results))
        found = {flat(m) for m in made}
    wanted = set(flat(product).split("."))
    assert any(wanted <= set(m.split(".")) for m in found), f"{where}: {names} makes {found}, not {product}"


def export_question(question):
    parts, proven = [], 0
    for n, part in enumerate(question["parts"]):
        proven += bool(check_part(f"{question['id']} {n + 1}", part))
        if "tap" in part or "turn" in part:
            parts.append(dict(ask=part["ask"], because=part["because"], show=[picture(s) for s in part.get("show", [])], choices=[], **export_spots(part)))
            continue
        drawn = part.get("drawn", False)
        to = part.get("to")
        first = unmarked(part.get("show", [None])[0])
        like = laid_out(first) if isinstance(first, (str, Drawn)) else None
        parts.append(dict(
            ask=part["ask"], because=part["because"], fixed=part.get("fixed", False), over=part.get("over"),
            show=[picture(s) for s in part.get("show", [])], apart=part.get("apart", False), to=to if to in (None, "?") else [picture(t, like) for t in ([to] if isinstance(to, str) else to)],
            choices=[dict(why=why, **{"mol" if drawn else "text": picture(c, like) if drawn else c})
                     for c, why in part["choices"]],
        ))
    checked = proven + sum(bool({"rule", "fact", "tap", "turn"} & set(p)) for p in question["parts"] if "proof" not in p)
    print(f"{question['id']:20} {len(parts)} question(s), {checked} checked")
    return dict(parts=parts, **{k: question[k] for k in ("kind", "chapter", "id", "title")})


# The Learn section


def export_reagent(reagent, chapters, problems):
    where, uses = reagent["id"], []
    for start, over, product, note, rule, chapter, *label in reagent["uses"]:
        check_rule(where, start, rule, product)
        assert not label or label[0] in label_of(product), f"{where}: {product} is {label_of(product)}, not {label[0]}"
        assert label or not set("@/") & set(product), f"{where}: say whether {product} is cis, trans, R or S"
        assert chapter in chapters, f"{where}: no chapter called {chapter}"
        uses.append(dict(show=[picture(start)], over=over, to=[picture(product, laid_out(start))], note=note, chapter=chapter))
    practice = reagent.get("practice", [])
    assert set(practice) <= set(problems), f"{where}: no problem called {set(practice) - set(problems)}"
    return dict(uses=uses, practice=practice, **{k: reagent[k] for k in ("id", "name", "full", "tags", "about", "traits", "watch")})


def check_names():
    """Stop unless OPSIN turns every accepted name back into the molecule that is drawn."""
    pairs = [(smiles, name) for group in NAMING for smiles, names, *_ in group["molecules"] for name in names]
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        read = py2opsin([name for _, name in pairs], output_format="SMILES")
    wrong = [f"{name} is {got or 'not a name'}, not {smiles}" for (smiles, name), got in zip(pairs, read)
             if not got or same(got) != same(smiles)]
    assert not wrong, "\n".join(wrong)
    print(f"{len(pairs)} names for {sum(len(g['molecules']) for g in NAMING)} molecules agree with OPSIN")


def export_naming(group):
    items = [dict(id=re.sub(r"[^a-z0-9]+", "-", names[0].lower()).strip("-"), mol=picture(smiles), names=names, hint=hint, how=how)
             for smiles, names, hint, how in group["molecules"]]
    return dict(items=items, **{k: group[k] for k in ("id", "title", "rules")})


if __name__ == "__main__":
    chapters = [dict(course=course, id=id, title=title, about=about)
                for course, group in CHAPTERS for id, title, about in group]
    questions = BASICS + ALKANES + STEREO + QUESTIONS + SYNTHESIS
    known, ids = {c["id"] for c in chapters}, [p["id"] for p in PROBLEMS + questions]
    assert len(ids) == len(set(ids)) and not known & set(ids), "every id must be different"
    for problem in PROBLEMS + questions:
        assert problem["chapter"] in known, f"{problem['id']}: no chapter called {problem['chapter']}"
    puzzles = [export(problem) for problem in PROBLEMS] + [export_question(question) for question in questions]
    reagents = [dict(title=title, items=[export_reagent(reagent, known, ids) for reagent in group]) for title, group in REAGENTS]
    check_names()
    naming = [export_naming(group) for group in NAMING]
    pages = [r["id"] for g in reagents for r in g["items"]] + [g["id"] for g in naming]
    assert len(set(pages)) == len(pages), "every id must be different"
    contents = json.dumps(chapters, ensure_ascii=False)
    lines = ",\n".join(json.dumps(p, separators=(",", ":"), ensure_ascii=False) for p in puzzles)
    text = f"// Made by export_puzzles.py. Edit the .py files instead.\nconst CHAPTERS={contents};\nconst PUZZLES=[\n{lines}\n];\n"
    for const, data in (("REAGENTS", reagents), ("NAMING", naming)):
        text += f"const {const}={json.dumps(data, separators=(',', ':'), ensure_ascii=False)};\n"
    target = Path(sys.argv[2])
    target.write_text(text, encoding="utf-8")
    # Browsers keep old files for a while, so the page asks for this exact version.
    page = target.with_name("index.html")
    version = hashlib.sha256(text.encode()).hexdigest()[:8]
    page.write_text(re.sub(r"puzzles\.js\?v=\w+", f"puzzles.js?v={version}", page.read_text(encoding="utf-8")),
                    encoding="utf-8")
