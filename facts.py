"""Works out answers that can be calculated or looked up, so the export can compare them with the
answers written by hand. A question names a fact and what to work it out from:

  fact=("lone pairs", "C[N:1](C)C")     the :1 marks the atom, which is circled on the site

Each function gets the question's part, the right choice and the values after the name, and stops
the export if they disagree.
"""
import re

from rdkit import Chem
from rdkit.Chem import AllChem
from rdkit.Chem.rdMolDescriptors import CalcMolFormula

import shapes

SUB, OUTER = str.maketrans("0123456789", "₀₁₂₃₄₅₆₇₈₉"), {"H": 1, "B": 3, "C": 4, "N": 5, "O": 6, "F": 7, "S": 6, "Cl": 7, "Br": 7, "I": 7}

# Approximate pKa values from textbook tables. The key is the acid.
PKA = {
    "Cl": -7, "[OH3+]": -1.7, "CC(O)=[NH2+]": -0.5, "OC(=O)C(F)(F)F": 0.2, "OC(=O)CCl": 2.9, "OC(=O)CCCl": 4.0,
    "[NH3+]c1ccccc1": 4.6, "CC(=O)O": 4.8, "Oc1ccccc1": 10, "CCS": 10.6, "CC[NH3+]": 10.7, "CCC[NH3+]": 10.7, "O": 15.7,
    "CCO": 16, "CCCO": 16, "C#C": 25, "C#CC": 25, "N": 38, "CCN": 38, "CCCN": 38, "C=C": 44, "CC": 50, "CCCC": 50,
}
# Boiling points in °C
BOILS = {
    "CCCCO": 118, "CCCC=O": 75, "CCOCC": 35, "CCCCC": 36, "CC(C)CC": 28, "CC(C)(C)C": 10,
    "CCCCCCC": 98, "CCCCCC": 69, "CCC(C)CC": 63, "CC(C)C(C)C": 58, "CCC(C)(C)C": 50,
}


def read(smiles):
    """The molecule, and the atom marked with :1 if there is one."""
    mol = Chem.MolFromSmiles(smiles)
    return mol, next((a for a in mol.GetAtoms() if a.GetAtomMapNum()), None)


def pka(smiles):
    return {Chem.CanonSmiles(k): v for k, v in PKA.items()}[Chem.CanonSmiles(smiles)]


def lone(atom):
    bonds = round(sum(b.GetBondTypeAsDouble() for b in atom.GetBonds())) + atom.GetTotalNumHs()
    return (OUTER[atom.GetSymbol()] - atom.GetFormalCharge() - bonds) // 2


def hydrogens(smiles):
    return str(read(smiles)[1].GetTotalNumHs())


def lone_pairs(smiles):
    return str(lone(read(smiles)[1]))


def formal_charge(element, bonds, pairs):
    return {0: "0", 1: "+1", -1: "−1"}[OUTER[element] - bonds - 2 * pairs]


def hybridization(smiles):
    return {"SP": "sp", "SP2": "sp²", "SP3": "sp³"}[str(read(smiles)[1].GetHybridization())]


def angle(smiles):
    return {"sp": "180°", "sp²": "120°", "sp³": "109.5°"}[hybridization(smiles)]


def formula(smiles):
    return CalcMolFormula(read(smiles)[0]).translate(SUB)


def pi_bonds(smiles):
    mol = read(smiles)[0]
    Chem.Kekulize(mol, clearAromaticFlags=True)
    return str(int(sum(b.GetBondTypeAsDouble() - 1 for b in mol.GetBonds())))


def sigma_bonds(smiles):
    return str(Chem.AddHs(read(smiles)[0]).GetNumBonds())


def unsaturation(text):
    count = {s: int(n or 1) for s, n in re.findall(r"([A-Z][a-z]?)(\d*)", text)}
    return str((2 * count["C"] + 2 + count.get("N", 0) - count.get("H", 0)) // 2)


def times_stronger(low, high):
    return f"{10 ** (high - low):,} times"


def skeleton(smiles, hydrogens_too=True):
    """The atoms and which are joined, ignoring bond orders and charges."""
    mol, plain = Chem.MolFromSmiles(smiles), Chem.RWMol()
    for a in mol.GetAtoms():
        new = Chem.Atom(a.GetSymbol())
        new.SetNoImplicit(True)
        new.SetIsotope(a.GetTotalNumHs() + 1 if hydrogens_too else 0)
        plain.AddAtom(new)
    for b in mol.GetBonds():
        plain.AddBond(b.GetBeginAtomIdx(), b.GetEndAtomIdx(), Chem.BondType.SINGLE)
    return Chem.MolToSmiles(plain), Chem.GetFormalCharge(mol)


def isomer(smiles, other):
    return formula(smiles) == formula(other) and Chem.CanonSmiles(smiles) != Chem.CanonSmiles(other)


def h_count(smiles):
    return sum(a.GetTotalNumHs() for a in Chem.MolFromSmiles(smiles).GetAtoms())


def only_right(part, right, test, what):
    """Stop unless the test is true for the right choice and for no other."""
    passed = [c for c, _ in part["choices"] if test(c)]
    assert passed == [right], f"{what} is true of {passed}, not only of {right}"


def quoted(part, table, word):
    """Every number quoted after the word in a choice's reason must be the one in the table."""
    for smiles, why in part["choices"]:
        for number in re.findall(rf"{word}[^.\d−]*(−?\d+(?:\.\d+)?)", why or ""):
            assert float(number.replace("−", "-")) == table(smiles), f"{smiles}: {word} {number}, not {table(smiles)}"


WORKED_OUT = {
    "hydrogens": hydrogens, "lone pairs": lone_pairs, "formal charge": formal_charge, "hybridization": hybridization,
    "angle": angle, "formula": formula, "pi bonds": pi_bonds, "sigma bonds": sigma_bonds, "unsaturation": unsaturation,
    "times stronger": times_stronger, "relationship": shapes.relationship, "R or S": shapes.chirality, "E or Z": shapes.chirality,
    "stereoisomers": lambda smiles: str(shapes.stereoisomers(smiles)),
    "alkane isomers": lambda carbons: str(shapes.alkane_isomers(carbons)),
    "different hydrogens": lambda smiles: str(shapes.different_hydrogens(smiles)),
    "oxygen to burn": lambda smiles: f"{shapes.oxygen_to_burn(smiles):g}",
    "barrier": lambda high, low: f"{high.energy() - low.energy():g} kJ/mol",
    "cost of flipping": lambda chair: f"{abs(chair.flip().energy() - chair.energy()):g} kJ/mol",
    "excess": lambda more, less: f"{more - less}%",
    "share from rotation": lambda pure, seen: f"{50 + 50 * seen / pure:g}%",
}
# Facts that must be true of the right choice and of no other. Each gets the choice, the question's part and the given values.
TRUE_OF_ONE = {
    "same molecule": lambda c, part: shapes.smiles_of(c) == shapes.smiles_of(part["show"][0]),
    "chiral": lambda c, part: shapes.is_chiral(c),
    "achiral": lambda c, part: not shapes.is_chiral(c),
    "meso": lambda c, part: shapes.is_meso(c),
    "racemic": lambda c, part: "." in c and shapes.is_chiral(c.split(".")[0]) and shapes.mirror(c.split(".")[0]) == shapes.smiles_of(c.split(".")[1]),
    "after a flip": lambda c, part: c.arrangement() == part["show"][0].flip().arrangement(),
    "name": lambda c, part: shapes.follows_rules(c, shapes.smiles_of(part["show"][0])),
    "molecule called": lambda c, part, name: shapes.smiles_of(c) == shapes.named(name),
}
# The right choice must have the lowest value, or the highest with "most" in the name
RANKED = {
    "least strain": lambda c: c.energy(), "most strain": lambda c: -c.energy(),
    "most stable isomer": shapes.lowest_chair, "boils lowest": lambda c: BOILS[c],
    "most ring strain": lambda c: -shapes.RING_STRAIN[len(Chem.MolFromSmiles(c).GetRingInfo().AtomRings()[0])],
    "least ring strain": lambda c: shapes.RING_STRAIN[len(Chem.MolFromSmiles(c).GetRingInfo().AtomRings()[0])],
}


def check_fact(part, right):
    name, *given = part["fact"]
    if name in WORKED_OUT:
        answer = WORKED_OUT[name](*given)
        assert answer == right, f"{name} gives {answer}, not {right}"
        marked = [s for s in given if isinstance(s, str) and ":1]" in s]
        assert not marked or part["show"] == marked, f"{name}: the drawing marks another atom"
    elif name in TRUE_OF_ONE:
        only_right(part, right, lambda c: TRUE_OF_ONE[name](c, part, *given), name)
    elif name in RANKED:
        values = sorted((RANKED[name](c), c == right) for c, _ in part["choices"])
        if name.endswith("strain") and "ring" not in name:
            assert len({shapes.smiles_of(c) for c, _ in part["choices"]}) == 1, "these are different molecules"
        assert values[0][1] and values[0][0] < values[1][0], f"{name}: {values}"
        if name.startswith("boils"):
            quoted(part, BOILS.get, "boils at")
    elif name == "highest priority":  # given each choice as SMILES that start at the bond
        groups = dict(zip((c for c, _ in part["choices"]), given[0]))
        only_right(part, right, lambda c: all(shapes.higher(groups[c], g) for k, g in groups.items() if k != c), name)
    elif name == "adds":  # given the alkene, the two new atoms and "syn" or "anti"
        drawn = set(map(shapes.smiles_of, (right if part.get("drawn") else part["to"]).split(".")))
        assert drawn == shapes.add_across(*given), f"the products are {shapes.add_across(*given)}, not {drawn}"
    elif name == "resonance form":  # the same atoms joined the same way, with the same total charge
        only_right(part, right, lambda c: skeleton(c) == skeleton(part["show"][0]), "resonance")
    elif name == "all resonance forms":
        assert len({skeleton(c) for c, _ in part["choices"]}) == 1, "these are not forms of one molecule"
        # The best form has the fewest charges, then a negative charge on the more electronegative atom
        pull = {"C": 2.55, "N": 3.04, "O": 3.44}

        def rank(c):
            atoms = Chem.MolFromSmiles(c).GetAtoms()
            empty = sum(lone(a) * 2 + round(sum(b.GetBondTypeAsDouble() for b in a.GetBonds()) + a.GetTotalNumHs()) * 2 < 8 for a in atoms)
            charges = sum(abs(a.GetFormalCharge()) for a in atoms)
            return empty, charges, -sum(pull[a.GetSymbol()] for a in atoms if a.GetFormalCharge() < 0)
        assert min((c for c, _ in part["choices"]), key=rank) == right, "another form should contribute more"
    elif name == "isomer":
        only_right(part, right, lambda c: isomer(c, part["show"][0]), "isomer")
    elif name == "strongest acid":
        smiles = dict(zip((c for c, _ in part["choices"]), given[0])) if given else {}
        find = lambda c: pka(smiles.get(c, c))  # noqa: E731
        assert min((c for c, _ in part["choices"]), key=find) == right, "another acid has a lower pKa"
        quoted(part, find, "pKa")
    elif name == "strongest base":  # given the conjugate acids, in the order of the choices
        acids = dict(zip((c for c, _ in part["choices"]), given[0]))
        for base, acid in acids.items():
            assert conjugate(acid, base), f"{base} is not the conjugate base of {acid}"
        assert max(acids, key=lambda c: pka(acids[c])) == right, "another base has a weaker conjugate acid"
        quoted(part, lambda c: pka(acids[c]), "pKa")
    elif name == "most acidic hydrogen":  # given a pKa for each marked choice
        values = dict(zip((c for c, _ in part["choices"]), given[0]))
        assert min(values, key=values.get) == right and len({Chem.CanonSmiles(re.sub(r":1\]", "]", c)) for c in values}) == 1
        quoted(part, values.get, "pKa")
    elif name == "conjugate base":
        only_right(part, right, lambda c: conjugate(part["show"][0], c), "conjugate base")
    elif name == "conjugate acid":
        only_right(part, right, lambda c: conjugate(c, part["show"][0]), "conjugate acid")
    elif name == "equilibrium":
        (acid, base), (made, new_acid) = part["show"], part["to"]
        assert conjugate(acid, made) and conjugate(new_acid, base), "a hydrogen is lost or gained"
        gap = pka(new_acid) - pka(acid)
        assert right == ("Neither, it’s nearly balanced" if abs(gap) < 1 else "The products" if gap > 0 else "The starting materials"), f"pKa gap {gap}"
    elif name == "form at pH":  # given the pH, the acid form and the base form
        ph, acid, base = given
        assert conjugate(acid, base) and right == (base if ph > pka(acid) else acid), "the other form wins at this pH"
    elif name == "boils highest":
        assert max((c for c, _ in part["choices"]), key=BOILS.get) == right, "another one boils higher"
        quoted(part, BOILS.get, "boils at")
    elif name == "no dipole":  # the C–Cl bonds of the drawing cancel
        def pull(c):
            mol = Chem.MolFromSmiles(c)
            AllChem.Compute2DCoords(mol)
            at = mol.GetConformer().GetPositions()
            ways = [at[b.GetEndAtomIdx()] - at[b.GetBeginAtomIdx()] if b.GetEndAtom().GetSymbol() == "Cl"
                    else at[b.GetBeginAtomIdx()] - at[b.GetEndAtomIdx()]
                    for b in mol.GetBonds() if "Cl" in (b.GetBeginAtom().GetSymbol(), b.GetEndAtom().GetSymbol())]
            return float(abs(sum(ways)).max())
        only_right(part, right, lambda c: pull(c) < 0.05, "no dipole")
    else:
        raise AssertionError(f"no fact called {name}")


def conjugate(acid, base):
    """True if the base is the acid without one H⁺."""
    (one, p), (two, q) = skeleton(acid, False), skeleton(base, False)
    return one == two and p - q == 1 and h_count(acid) - h_count(base) == 1
