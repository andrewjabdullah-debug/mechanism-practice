"""Writes puzzles.js from the reactions in reactions.py. Needs rdkit and numpy, not Manim.

Run: python export_puzzles.py path/to/visualchem/src puzzles.js

It stops with an error if any reaction gives products other than the ones written by hand, gains
or loses charge, or puts too many electrons around an atom.
"""
import hashlib
import json
import math
import re
import sys
import types
from pathlib import Path

import numpy as np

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
from visualchem import Reaction, layout  # noqa: E402
from visualchem.drawing import Mechanism  # noqa: E402

from reactions import CHAPTERS, EQUIVALENT, PROBLEMS  # noqa: E402


def num(value):
    return round(float(value), 3) + 0.0


def name(key):
    return f"{key[0]}-{key[1]}"


# Checking


def flat(smiles):
    return Chem.MolToSmiles(Chem.MolFromSmiles(smiles), isomericSmiles=False)


def check(puzzle, reaction, states):
    where = puzzle["id"]
    made, wanted = sorted(map(flat, reaction.products)), sorted(map(flat, puzzle["makes"]))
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
        **{k: puzzle[k] for k in ("chapter", "id", "title", "task", "reagents", "result")},
    )


if __name__ == "__main__":
    chapters = [dict(course=course, id=id, title=title, about=about)
                for course, group in CHAPTERS for id, title, about in group]
    known, ids = {c["id"] for c in chapters}, [p["id"] for p in PROBLEMS]
    assert len(ids) == len(set(ids)) and not known & set(ids), "every id must be different"
    for problem in PROBLEMS:
        assert problem["chapter"] in known, f"{problem['id']}: no chapter called {problem['chapter']}"
    puzzles = [export(problem) for problem in PROBLEMS]
    contents = json.dumps(chapters, ensure_ascii=False)
    lines = ",\n".join(json.dumps(p, separators=(",", ":"), ensure_ascii=False) for p in puzzles)
    text = f"// Made by export_puzzles.py. Edit reactions.py instead.\nconst CHAPTERS={contents};\nconst PUZZLES=[\n{lines}\n];\n"
    target = Path(sys.argv[2])
    target.write_text(text, encoding="utf-8")
    # Browsers keep old files for a while, so the page asks for this exact version.
    page = target.with_name("index.html")
    version = hashlib.sha256(text.encode()).hexdigest()[:8]
    page.write_text(re.sub(r"puzzles\.js\?v=\w+", f"puzzles.js?v={version}", page.read_text(encoding="utf-8")),
                    encoding="utf-8")
