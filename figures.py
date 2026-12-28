"""Drawings that a flat structure can't give: chairs, Newman projections and Fischer projections.

Each figure knows its real 3D arrangement. ``smiles`` is worked out from that, and so is the
drawing, so the two can't disagree. Groups are written as they appear in the drawing.
"""
import math

import numpy as np
from rdkit import Chem

GROUPS = {  # what is drawn -> SMILES, joined through its first atom
    "H": "[H]", "CH₃": "C", "CH₂CH₃": "CC", "CH(CH₃)₂": "C(C)C", "C(CH₃)₃": "C(C)(C)C", "OH": "O", "NH₂": "N", "F": "F",
    "Cl": "Cl", "Br": "Br", "CHO": "C=O", "COOH": "C(=O)O", "CH₂OH": "CO",
}
BACKWARDS = {  # how a group is written when it is to the left of its bond
    "CH₃": "H₃C", "CH₂CH₃": "H₃CH₂C", "CH(CH₃)₂": "(H₃C)₂HC", "C(CH₃)₃": "(H₃C)₃C", "OH": "HO", "NH₂": "H₂N", "CHO": "OHC",
    "COOH": "HOOC", "CH₂OH": "HOH₂C",
}
# Costs in kJ/mol, as in textbook tables
ECLIPSED = {("CH₃", "CH₃"): 11, ("CH₃", "H"): 6, ("H", "H"): 4}
GAUCHE = {("CH₃", "CH₃"): 3.8}
AXIAL = {"H": 0, "F": 1.0, "Cl": 2.0, "Br": 2.0, "OH": 4.2, "CH₃": 7.6, "CH₂CH₃": 8.0, "CH(CH₃)₂": 9.2, "C(CH₃)₃": 22.8}

LEAN, TILT, TALL = 8, 18, 1.4  # how a chair is turned, tilted and stretched, so that all twelve bonds are clear


def number(value):
    return round(float(value), 3) + 0.0


def build(core, joins, hung):
    """SMILES of ``core`` carbons joined by ``joins``, each carrying groups in known directions.

    hung[i] is a list of (group, direction). A direction points from the carbon to what is there;
    a group that is an int is another core carbon.
    """
    mol = Chem.RWMol()
    for _ in range(core):
        mol.AddAtom(Chem.Atom("C"))
    for a, b in joins:
        mol.AddBond(a, b, Chem.BondType.SINGLE)
    ways = [{} for _ in range(core)]
    for i, groups in enumerate(hung):
        for group, way in groups:
            if isinstance(group, int):
                ways[i][group] = np.array(way, float)
                continue
            piece, first = Chem.MolFromSmiles(GROUPS[group], sanitize=False), mol.GetNumAtoms()
            mol.InsertMol(piece)
            mol.AddBond(i, first, Chem.BondType.SINGLE)
            ways[i][first] = np.array(way, float)
    for i, way in enumerate(ways):
        assert len(way) == 4, f"carbon {i + 1} has {len(way)} neighbours"
        a, b, c, d = (way[bond.GetOtherAtomIdx(i)] for bond in mol.GetAtomWithIdx(i).GetBonds())
        # Seen from the first neighbour, do the other three run counterclockwise?
        turn = np.dot(a, np.cross(b, c) + np.cross(c, d) + np.cross(d, b))
        mol.GetAtomWithIdx(i).SetChiralTag(Chem.ChiralType.CHI_TETRAHEDRAL_CCW if turn > 0 else Chem.ChiralType.CHI_TETRAHEDRAL_CW)
    mol = mol.GetMol()
    Chem.SanitizeMol(mol)
    mol = Chem.RemoveHs(mol)
    Chem.AssignStereochemistry(mol, cleanIt=True, force=True)
    return Chem.CanonSmiles(Chem.MolToSmiles(mol))


class Figure:
    def __eq__(self, other):
        return isinstance(other, Figure) and self.key() == other.key()

    def __hash__(self):
        return hash(self.key())

    def __repr__(self):
        return f"{type(self).__name__}{self.key()}"


class Chair(Figure):
    """A cyclohexane chair. ``groups`` is {position: (group, "up" or "down")}, with positions 1 to 6.

    Carbon 1 has its axial bond pointing up, unless the chair is flipped. ``every`` draws all twelve bonds.
    """

    def __init__(self, groups=None, flipped=False, every=False):
        self.groups, self.flipped, self.every = dict(groups or {}), flipped, every

    def key(self):
        return tuple(sorted(self.groups.items())), self.flipped, self.every

    def flip(self):
        return Chair(self.groups, not self.flipped, self.every)

    def axial(self, position):
        """True if the group there is axial."""
        return self.is_axial(position, self.groups[position][1])

    def is_axial(self, position, way):
        return ((position % 2 == 1) == (way == "up")) != self.flipped

    def arrangement(self):
        """The molecule, and which groups are axial. Two drawings of one chair agree, however they are turned."""
        return self.smiles, sorted((group, self.axial(p)) for p, (group, _) in self.groups.items())

    def energy(self):
        """The cost of every axial group, in kJ/mol."""
        return sum(AXIAL[group] for p, (group, _) in self.groups.items() if self.axial(p))

    def geometry(self):
        """Ring positions and, for each carbon, the directions of its up and down bonds."""
        ring, ways = [], []
        for k in range(6):
            turn = math.radians((60 + LEAN if self.flipped else 60 - LEAN) - 60 * k)  # the two chairs mirror each other
            out = np.array([math.cos(turn), math.sin(turn), 0])
            high = (k % 2 == 0) != self.flipped
            ring.append(out * 0.943 + np.array([0, 0, 1 / 6 if high else -1 / 6]))
            axial = np.array([0, 0, 1.0 if high else -1.0])
            equatorial = out * 0.943 - axial / 3
            ways.append({"up": axial if high else equatorial, "down": equatorial if high else axial})
        return ring, ways

    @property
    def smiles(self):
        ring, ways = self.geometry()
        hung = []
        for k in range(6):
            group, way = self.groups.get(k + 1, ("H", "up"))
            other = "down" if way == "up" else "up"
            hung.append([(group, ways[k][way]), ("H", ways[k][other]), ((k + 1) % 6, ring[(k + 1) % 6] - ring[k]), ((k - 1) % 6, ring[k - 1] - ring[k])])
        return build(6, [(k, (k + 1) % 6) for k in range(6)], hung)

    def picture(self):
        ring, ways = self.geometry()
        tilt = math.radians(TILT)

        def flat(p):  # x is to the right, y is away from you and z is up; seen from a little above
            return np.array([p[0] * 1.3, p[2] * TALL * math.cos(tilt) + p[1] * math.sin(tilt)])
        lines, texts, spots = [], [], []
        for k in range(6):
            a, b = ring[k], ring[(k + 1) % 6]
            lines.append([*flat(a), *flat(b), 0.085 if a[1] < -0.3 and b[1] < -0.3 else 0.052])
            for way in ("up", "down"):
                group = self.groups[k + 1][0] if self.groups.get(k + 1, (0, 0))[1] == way else None
                if not (group or self.every):
                    continue
                start = flat(a)
                along = flat(a + ways[k][way]) - start
                along *= 0.72 / np.linalg.norm(along)
                lines.append([*start, *(start + along), 0.052])
                spots.append(dict(at=start + along, axial=self.is_axial(k + 1, way), way=way))
                if group:
                    texts.append(label(group, start, along))
        return pack(lines, texts, spots)


class Newman(Figure):
    """Looking along a C–C bond. ``front`` starts at the top and goes clockwise, 120° apart.

    ``back`` does the same, starting ``turn`` degrees clockwise from the top.
    """

    def __init__(self, front, back, turn=60):
        self.front, self.back, self.turn = list(front), list(back), turn % 360

    def key(self):
        return tuple(self.front), tuple(self.back), self.turn

    def turned(self, turn):
        return Newman(self.front, self.back, turn)

    def pairs(self):
        """Every front group with every back group, and the angle between them."""
        for i, f in enumerate(self.front):
            for j, b in enumerate(self.back):
                gap = abs((self.turn + 120 * j - 120 * i + 180) % 360 - 180)
                yield f, b, gap

    def energy(self):
        """Strain in kJ/mol, adding up what is eclipsed or gauche."""
        total = 0
        for f, b, gap in self.pairs():
            table = {0: ECLIPSED, 60: GAUCHE}.get(gap, {})
            total += table.get(tuple(sorted((f, b), reverse=False)), table.get((b, f), 0))
        return round(total, 1)

    def conformation(self):
        """What it is called, for a molecule with one large group on each carbon."""
        gap = next(gap for f, b, gap in self.pairs() if "H" not in (f, b))
        return {0: "Fully eclipsed", 60: "Gauche", 120: "Eclipsed", 180: "Anti"}[gap]

    @property
    def smiles(self):
        def ways(groups, first, z):
            return [(g, (math.sin(math.radians(first + 120 * k)), math.cos(math.radians(first + 120 * k)), z)) for k, g in enumerate(groups)]
        # x is to the right, y is up and z is towards you, so the front carbon's groups lean forward
        return build(2, [(0, 1)], [[*ways(self.front, 0, 0.35), (1, (0, 0, -1))], [*ways(self.back, self.turn, -0.35), (0, (0, 0, 1))]])

    def picture(self):
        return dict(newman=dict(front=self.front, back=self.back, turn=self.turn))


class Fischer(Figure):
    """A Fischer projection. ``rows`` is [(left, right), ...] from the top carbon down."""

    def __init__(self, top, rows, bottom):
        self.top, self.rows, self.bottom = top, [tuple(r) for r in rows], bottom

    def key(self):
        return self.top, tuple(self.rows), self.bottom

    @property
    def smiles(self):
        n = len(self.rows)
        hung = [[(left, (-1, 0, 1)), (right, (1, 0, 1)), (self.top if i == 0 else i - 1, (0, 1, -1)),
                 (self.bottom if i == n - 1 else i + 1, (0, -1, -1))] for i, (left, right) in enumerate(self.rows)]
        return build(n, [(i, i + 1) for i in range(n - 1)], hung)

    def picture(self):
        n, reach = len(self.rows), 0.72
        lines, texts = [[0, reach, 0, -(n - 1) - reach, 0.052]], [label(self.top, (0, 0), (0, reach)), label(self.bottom, (0, 1 - n), (0, -reach))]
        for i, (left, right) in enumerate(self.rows):
            lines.append([-reach, -i, reach, -i, 0.052])
            texts += [label(left, (0, -i), (-reach, 0)), label(right, (0, -i), (reach, 0))]
        return pack(lines, texts, [])


class Drawn(Figure):
    """An ordinary structure, drawn from another side so that it can be compared.

    ``turn`` turns the page by that many degrees, ``over`` turns the molecule over like a pancake,
    ``bend`` lists four atoms in a row whose middle bond is turned by half a turn, and ``hydrogens``
    draws the hydrogens that are written out in the SMILES.
    """

    def __init__(self, smiles, turn=0, over=False, bend=(), hydrogens=False):
        self.smiles, self.turn, self.over, self.bend, self.hydrogens = smiles, turn, over, tuple(bend), hydrogens

    def key(self):
        return Chem.CanonSmiles(self.smiles), self.turn, self.over, self.bend


def label(group, start, along):
    """Where to write a group: just past the end of its bond."""
    x, y = start[0] + along[0], start[1] + along[1]
    if abs(along[0]) > 0.55 * abs(along[1]):
        left = along[0] < 0
        return [x + (-0.08 if left else 0.08), y, BACKWARDS.get(group, group) if left else group, "end" if left else "start", group]
    # Above or below: centred on the first letter
    return [x - (0.17 if len(group) == 1 else 0.17), y + (0.24 if along[1] > 0 else -0.24), group, "start", group]


def box_of(text):
    """The left, bottom, right and top of a written group."""
    x, y, group, side = text[:4]
    wide = sum(0.17 if c in "₂₃()" else 0.13 if c in "lr" else 0.335 for c in group)
    return (x - wide, y - 0.18, x, y + 0.18) if side == "end" else (x, y - 0.18, x + wide, y + 0.18)


def clashes(lines, texts):
    """How many groups are written over each other or over a bond."""
    boxes = [box_of(t) for t in texts]
    count = sum(a[0] < b[2] and b[0] < a[2] and a[1] < b[3] and b[1] < a[3] for i, a in enumerate(boxes) for b in boxes[:i])
    for left, low, right, high in boxes:
        for x1, y1, x2, y2, _ in lines:
            points = [(x1 + (x2 - x1) * k / 40, y1 + (y2 - y1) * k / 40) for k in range(41)]
            count += any(left < x < right and low < y < high for x, y in points)
    return count


def pack(lines, texts, spots):
    """The numbers the page needs, and a box around everything."""
    assert not clashes(lines, texts), f"groups are written over each other: {[t[2] for t in texts]}"
    boxes = [box_of(t) for t in texts]
    xs = [v for l in lines for v in (l[0], l[2])] + [v for b in boxes for v in (b[0], b[2])]
    ys = [v for l in lines for v in (l[1], l[3])] + [v for b in boxes for v in (b[1] - 0.04, b[3] + 0.04)]
    xs += [s["at"][0] + d for s in spots for d in (-0.25, 0.25)] if not texts else []
    ys += [s["at"][1] + d for s in spots for d in (-0.25, 0.25)] if not texts else []
    return dict(lines=[[number(v) for v in l] for l in lines], texts=[[number(t[0]), number(t[1]), t[2], t[3]] for t in texts],
                box=[number(min(xs)), number(min(ys)), number(max(xs)), number(max(ys))], spots=[[number(v) for v in s["at"]] for s in spots])
