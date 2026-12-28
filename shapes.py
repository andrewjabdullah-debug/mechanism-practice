"""Works out answers about alkanes, conformations and stereochemistry, for facts.py and the export."""
import itertools
import re
import warnings
from functools import lru_cache

import numpy as np
from py2opsin import py2opsin
from rdkit import Chem
from rdkit.Chem import AllChem, rdCIPLabeler, rdMolDescriptors
from rdkit.Chem.EnumerateStereoisomers import EnumerateStereoisomers

from figures import Chair, Figure, Newman

# Total ring strain and strain-free burning, in kJ/mol, from textbook tables
RING_STRAIN = {3: 115, 4: 110, 5: 26, 6: 0, 7: 26}
CARBON_TYPES = {1: "primary", 2: "secondary", 3: "tertiary", 4: "quaternary"}
HOW_MANY = {0: "no other carbons", 1: "one other carbon", 2: "two other carbons", 3: "three other carbons", 4: "four other carbons"}


def smiles_of(what):
    """The canonical SMILES of a SMILES or a figure, without any :1 mark."""
    text = what.smiles if isinstance(what, Figure) else what
    return Chem.CanonSmiles(re.sub(r":1\]", "]", text))


def labelled(smiles):
    mol = Chem.MolFromSmiles(smiles)
    rdCIPLabeler.AssignCIPLabels(mol)
    return mol


def chirality(what):
    """R or S for the stereocenter, or for the one marked with :1. E or Z if there is a double bond instead."""
    text = what.smiles if isinstance(what, Figure) else what
    marked = next((a.GetIdx() for a in Chem.MolFromSmiles(text).GetAtoms() if a.GetAtomMapNum()), None)
    mol = labelled(re.sub(r":1\]", "]", text))
    atoms = [a for a in mol.GetAtoms() if a.HasProp("_CIPCode") and marked in (None, a.GetIdx())]
    (code,) = [x.GetProp("_CIPCode") for x in atoms or [b for b in mol.GetBonds() if b.HasProp("_CIPCode")]]
    return code


def mirror(what):
    mol = Chem.MolFromSmiles(smiles_of(what))
    for atom in mol.GetAtoms():
        atom.InvertChirality()
    return Chem.CanonSmiles(Chem.MolToSmiles(mol))


def is_chiral(what):
    return smiles_of(what) != mirror(what)


def stereocenters(smiles):
    """Numbers of the atoms that are stereocenters, whether or not the drawing shows which way."""
    found = Chem.FindMolChiralCenters(Chem.MolFromSmiles(smiles), includeUnassigned=True, useLegacyImplementation=False)
    return {i for i, _ in found}


def is_meso(what):
    return bool(stereocenters(smiles_of(what))) and not is_chiral(what)


def relationship(one, other):
    a, b = smiles_of(one), smiles_of(other)
    plain = [Chem.CanonSmiles(Chem.MolToSmiles(Chem.MolFromSmiles(s), isomericSmiles=False)) for s in (a, b)]
    if plain[0] != plain[1]:
        assert formula(a) == formula(b), "these are not isomers"
        return "Constitutional isomers"
    if a == b:
        return "The same molecule"
    return "Enantiomers" if mirror(a) == b else "Diastereomers"


def formula(smiles):
    return rdMolDescriptors.CalcMolFormula(Chem.MolFromSmiles(smiles))


def stereoisomers(smiles):
    plain = Chem.MolFromSmiles(Chem.MolToSmiles(Chem.MolFromSmiles(smiles), isomericSmiles=False))
    return len({Chem.CanonSmiles(Chem.MolToSmiles(m)) for m in EnumerateStereoisomers(plain)})


def higher(one, other):
    """True if the first group wins by the rules for R and S. Both are SMILES that start at the bond."""
    def reading(a, b):  # seen from iodine, a then b then H turn the same way each time
        mol = labelled(f"I[C@]({a})({b})[H]")
        return next(at.GetProp("_CIPCode") for at in mol.GetAtoms() if at.HasProp("_CIPCode") and any(n.GetSymbol() == "I" for n in at.GetNeighbors()))
    if "[H]" in (one, other):
        return other == "[H]"
    return reading(one, other) == reading("Cl", "F")


# Adding to a double bond


def add_across(alkene, first, second, way):
    """Every product of adding two groups to the same face (syn) or opposite faces (anti)."""
    mol = Chem.AddHs(Chem.MolFromSmiles(alkene))
    AllChem.Compute2DCoords(mol)
    xyz = mol.GetConformer().GetPositions()
    a, b = next((x.GetBeginAtomIdx(), x.GetEndAtomIdx()) for x in mol.GetBonds() if x.GetBondTypeAsDouble() == 2)
    made = set()
    for (one, two), face in itertools.product(((first, second), (second, first)), (1, -1)):
        new = Chem.RWMol(mol)
        for bond in new.GetBonds():
            bond.SetStereo(Chem.BondStereo.STEREONONE)
            bond.SetBondDir(Chem.BondDir.NONE)
        new.GetBondBetweenAtoms(a, b).SetBondType(Chem.BondType.SINGLE)
        for carbon, symbol, side in ((a, one, face), (b, two, face if way == "syn" else -face)):
            atom = new.AddAtom(Chem.Atom(symbol))
            new.AddBond(carbon, atom, Chem.BondType.SINGLE)
            ways = [np.array([0, 0, side]) if n == atom else xyz[n] - xyz[carbon]
                    for n in (x.GetOtherAtomIdx(carbon) for x in new.GetAtomWithIdx(carbon).GetBonds())]
            p, q, r, s = ways
            turn = np.dot(p, np.cross(q, r) + np.cross(r, s) + np.cross(s, q))
            new.GetAtomWithIdx(carbon).SetChiralTag(
                Chem.ChiralType.CHI_TETRAHEDRAL_CCW if turn > 0 else Chem.ChiralType.CHI_TETRAHEDRAL_CW)
        done = new.GetMol()
        Chem.SanitizeMol(done)
        made.add(Chem.CanonSmiles(Chem.MolToSmiles(Chem.RemoveHs(done))))
    return made


# Alkanes


@lru_cache(None)
def named(name):
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        found = py2opsin([name], output_format="SMILES")[0]
    return found and Chem.CanonSmiles(found)


ROOTS = {"but": 4, "pent": 5, "hex": 6, "hept": 7, "oct": 8, "non": 9, "dec": 10}


def follows_rules(name, smiles):
    """True if the name uses the longest chain, the lowest numbers and the alphabet. For alkanes."""
    mol = Chem.MolFromSmiles(smiles)
    size = ROOTS[re.search(r"(but|pent|hex|hept|oct|non|dec)ane$", name)[1]]
    cited = [int(n) for part in re.findall(r"([\d,]+)-", name) for n in part.split(",")]
    numbers = sorted(cited)
    groups = [re.sub(r"^(di|tri|tetra)(?=methyl|ethyl|propyl)", "", g) for g in re.findall(r"(?:methyl|ethyl|propyl|di\w*?yl|tri\w*?yl)", name)]
    if groups != sorted(groups) or named(name) != Chem.CanonSmiles(smiles):
        return False
    if mol.GetRingInfo().NumRings():
        ring = set(mol.GetRingInfo().AtomRings()[0])
        order = [list(r) for k in range(len(ring)) for r in (np.roll(mol.GetRingInfo().AtomRings()[0], k), np.roll(mol.GetRingInfo().AtomRings()[0], k)[::-1])]
        best = min(locants(mol, chain) for chain in order)
        assert len(cited) < 3, "ties between three groups on a ring are not covered"
        return "cyclo" in name and size == len(ring) and cited == best  # in a tie, the first group gets the lower number
    ends = [a.GetIdx() for a in mol.GetAtoms() if a.GetDegree() == 1]
    chains = [list(Chem.GetShortestPath(mol, i, j)) for i in ends for j in ends if i != j]
    longest = max(map(len, chains))
    chains = [c for c in chains if len(c) == longest]
    most = max(len(locants(mol, c)) for c in chains)
    return size == longest and numbers == min(locants(mol, c) for c in chains if len(locants(mol, c)) == most)


def locants(mol, chain):
    return [int(n) + 1 for n, i in enumerate(chain) for x in mol.GetAtomWithIdx(int(i)).GetNeighbors() if x.GetIdx() not in chain]


def alkane_isomers(carbons):
    """Every alkane with this many carbons, ignoring stereoisomers."""
    found = {"C"}
    for _ in range(carbons - 1):
        bigger = set()
        for smiles in found:
            mol = Chem.MolFromSmiles(smiles)
            for atom in mol.GetAtoms():
                if atom.GetDegree() < 4:
                    new = Chem.RWMol(mol)
                    new.AddBond(atom.GetIdx(), new.AddAtom(Chem.Atom("C")), Chem.BondType.SINGLE)
                    bigger.add(Chem.CanonSmiles(Chem.MolToSmiles(new)))
        found = bigger
    return len(found)


def different_hydrogens(smiles):
    """How many products come from swapping one H for another atom, ignoring stereoisomers."""
    mol = Chem.MolFromSmiles(smiles)
    ranks = Chem.CanonicalRankAtoms(mol, breakTies=False)
    return len({ranks[a.GetIdx()] for a in mol.GetAtoms() if a.GetTotalNumHs()})


def oxygen_to_burn(smiles):
    mol = Chem.AddHs(Chem.MolFromSmiles(smiles))
    count = [a.GetSymbol() for a in mol.GetAtoms()]
    return count.count("C") + count.count("H") / 4


def lowest_chair(smiles):
    """The strain of the better chair of a cyclohexane with two methyls. Neighbours are ignored."""
    return min(chair.energy() for spot, way, flipped in itertools.product((2, 3, 4), ("up", "down"), (False, True))
               for chair in [Chair({1: ("CH₃", "up"), spot: ("CH₃", way)}, flipped)] if smiles_of(smiles) in (chair.smiles, mirror(chair)))


# Questions answered on the drawing itself. Each spot gets a verdict: None if it is right, or why it is wrong.


def judge_atoms(smiles, every):
    mol = Chem.MolFromSmiles(re.sub(r":1\]", "]", smiles))
    centres, verdicts = stereocenters(re.sub(r":1\]", "]", smiles)), {}
    ranks = Chem.CanonicalRankAtoms(mol, breakTies=False)
    for atom in mol.GetAtoms():
        if atom.GetSymbol() != "C":
            continue
        i, near = atom.GetIdx(), [n.GetIdx() for n in atom.GetNeighbors()]
        if every == "stereocenter":
            if i in centres:
                verdicts[i] = None
            elif any(b.GetBondTypeAsDouble() > 1 for b in atom.GetBonds()):
                verdicts[i] = "The pink carbon has a double bond, so it doesn’t have four separate groups."
            elif atom.GetTotalNumHs() > 1:
                verdicts[i] = f"The pink carbon has {'two' if atom.GetTotalNumHs() == 2 else 'three'} hydrogens, and those are the same as each other."
            else:
                assert len({ranks[n] for n in near}) < len(near), f"atom {i} needs a reason"
                verdicts[i] = "Two of the groups on the pink carbon are the same."
        else:
            kind = sum(n.GetSymbol() == "C" for n in atom.GetNeighbors())
            verdicts[i] = None if CARBON_TYPES.get(kind) == every else \
                f"The pink carbon is joined to {HOW_MANY[kind]}, so it is {CARBON_TYPES[kind]}."
    return verdicts


def judge_chair(chair, every):
    """``every`` is "axial", "equatorial", "axial up" and so on, or (group, name) to finish a molecule."""
    verdicts = {}
    for position, way in itertools.product(range(1, 7), ("up", "down")):
        lies = "axial" if chair.is_axial(position, way) else "equatorial"
        spot = position, way
        if isinstance(every, str):
            kind, *side = every.split()
            if lies != kind:
                verdicts[spot] = "The pink bond is straight up or down, so it is axial." if lies == "axial" else \
                    "The pink bond points out to the side, so it is equatorial."
            else:
                verdicts[spot] = None if not side or side[0] == way else f"That one is {lies}, but it points {way}."
            continue
        group, name = every
        if position in chair.groups:
            continue
        (home, (_, there)), = chair.groups.items()
        apart = min((position - home) % 6, (home - position) % 6)
        wanted = int(re.search(r"1-\w+-(\d)", name)[1]) - 1
        made = smiles_of(Chair({**chair.groups, position: (group, way)}))
        if made in (named(name), mirror(named(name))):
            verdicts[spot] = None
        elif apart != wanted:
            verdicts[spot] = f"That would be 1,{apart + 1}. Count around the ring from the carbon with {chair.groups[home][0]}."
        else:
            verdicts[spot] = f"That bond points {way} and the {chair.groups[home][0]} points {there}, so this would be {'cis' if way == there else 'trans'}."
    return verdicts


def judge_turns(newman, every):
    """Which positions of the back carbon are right. ``every`` is "lowest", "highest" or "gauche"."""
    energies, verdicts = [newman.turned(t).energy() for t in range(0, 360, 60)], {}
    for turn, energy in zip(range(0, 360, 60), energies):
        now = newman.turned(turn)
        close = min(gap for f, b, gap in now.pairs() if f == b == "CH₃")
        lined = turn % 120 == 0
        if every == "gauche":
            right = now.conformation() == "Gauche"
        else:
            right = energy == {"lowest": min, "highest": max}[every](energies)
        if right:
            verdicts[turn] = None
        elif every == "highest":
            verdicts[turn] = "Some bonds are lined up, but no CH₃ is lined up with another CH₃ yet." if lined else \
                "This is staggered, so nothing is lined up. That is a low point."
        elif lined:
            verdicts[turn] = "The bonds in front hide the bonds behind, so this is eclipsed."
        elif every == "gauche":
            verdicts[turn] = "This is staggered, but the CH₃ groups are 180° apart. That is anti."
        else:
            count = sum(gap == close for f, b, gap in now.pairs() if f == b == "CH₃")
            verdicts[turn] = f"This is staggered, but the CH₃ on the back carbon is only 60° from {'two' if count > 1 else 'a'} CH₃ group{'s' if count > 1 else ''} in front. It can do better."
    return energies, verdicts
