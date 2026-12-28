"""The chapters of the site, and every problem in them.

CHAPTERS sets the order and wording of the chapters. A problem names its chapter by id, and the
problems of a chapter appear in the order they are written here. To move one, change its chapter.

Each problem is a dict:
  chapter          the id of its chapter.
  id, title, task  what the student sees. task must rule out other sensible answers.
  reagents         what a chemist would put in the flask, beside the starting material.
  reactants        SMILES, one per molecule, in the order atoms are numbered.
  steps            (caption, [(from, to), ...]) for each step, in visualchem's arrow language.
  result           what to say at the end.
  makes            the products, written out by hand. The export stops if visualchem disagrees.
  ask              optional goal for each step, for when more than one next step is reasonable.
  enter            optional {molecule: step} for a molecule that is only added at a later step.
  also             optional [(step, note, arrows)] for other right answers. note is shown, and the
                   main version is animated. Equivalent atoms are found without listing them.
  poses            optional atom positions for each state, in bond lengths, to suit a phone.
"""

# (id, title, what it covers), in the order of a typical two-semester course
CHAPTERS = [
    ("Organic Chemistry I", [
        ("bonding", "Structure and bonding", "Lewis structures, hybridization and resonance"),
        ("acid-base", "Acids and bases", "pKa, and which way a proton moves"),
        ("alkanes", "Alkanes and cycloalkanes", "Naming, conformations and chairs"),
        ("stereochemistry", "Stereochemistry", "Chirality, R and S, enantiomers and diastereomers"),
        ("substitution", "Substitution reactions", "SN1 and SN2"),
        ("elimination", "Elimination reactions", "E1 and E2"),
        ("alkenes", "Alkenes", "Adding across a double bond"),
        ("alkynes", "Alkynes", "Adding across a triple bond, and acetylide ions"),
        ("radicals", "Radical reactions", "Halogenation and radical stability"),
        ("alcohols", "Alcohols, ethers and epoxides", "Making them, and turning OH into something else"),
        ("spectroscopy", "Spectroscopy", "IR, NMR and mass spectra"),
    ]),
    ("Organic Chemistry II", [
        ("conjugation", "Conjugated systems", "Dienes and the Diels-Alder reaction"),
        ("aromatics", "Aromatic compounds", "Aromaticity and substitution on the ring"),
        ("carbonyls", "Aldehydes and ketones", "Adding to the C=O bond"),
        ("acids", "Carboxylic acids and derivatives", "Swapping the group on a carbonyl"),
        ("enolates", "Enols and enolates", "Reactions at the carbon beside C=O"),
        ("amines", "Amines", "Making them, and their reactions as bases and nucleophiles"),
        ("biomolecules", "Biological molecules", "Carbohydrates, amino acids and lipids"),
    ]),
]

# Where the atoms of LDA sit in the enolate puzzle
LDA = [(-1.866, -1), (-1, -1.5), (-1, -2.5), (-.134, -1), (.732, -1.5), (1.6, -1), (.732, -2.5)]

EQUIVALENT = "Right. Those atoms are equivalent, so this shows the same reaction."

PROBLEMS = [
    dict(
        chapter="substitution", id="sn2", title="SN2 substitution", task="Swap bromide for hydroxide.",
        reagents="NaOH", reactants=["[OH-]", "CBr"], show_h="C1",
        steps=[("Hydroxide attacks from behind as bromide leaves.",
                [("O1 lone pair", "C1"), ("C1-Br1 bond", "Br1")])],
        result="You made methanol and bromide, and the carbon turned inside out.",
        makes=["CO", "[Br-]"],
    ),
    dict(
        chapter="alcohols", id="williamson", title="Williamson ether synthesis", task="Join ethoxide to iodomethane.",
        reagents="NaOEt", reactants=["CC[O-]", "CI"],
        steps=[("Ethoxide attacks carbon as iodide leaves. This is an SN2 reaction.",
                [("O1 lone pair", "C3"), ("C3-I1 bond", "I1")])],
        result="You made methoxyethane, an ether, and iodide.",
        makes=["CCOC", "[I-]"],
    ),
    dict(
        chapter="alcohols", id="epoxide", title="Epoxide opening", task="Open the ring with methoxide, under basic conditions.",
        reagents="NaOMe, MeOH", reactants=["C[O-]", "CC1CO1", "[H]OC"],
        steps=[("Methoxide attacks the less crowded carbon and the strained ring opens.",
                [("O1 lone pair", "C4"), ("C4-O2 bond", "O2")]),
               ("The new alkoxide takes a hydrogen from methanol.",
                [("O2 lone pair", "H1"), ("H1-O3 bond", "O3")])],
        result="You made 1-methoxypropan-2-ol. Methoxide is given back.",
        makes=["COCC(C)O", "C[O-]"],
    ),
    dict(
        chapter="substitution", id="sn1", title="SN1 substitution", task="Swap bromide for water, one step at a time.",
        reagents="H₂O", reactants=["CC(C)(C)Br", "[H]O", "O"],
        steps=[("Bromide leaves first, and a carbocation is left behind.", [("C2-Br1 bond", "Br1")]),
               ("Water attacks the flat carbocation.", [("O1 lone pair", "C2")]),
               ("A second water takes the extra hydrogen.",
                [("O2 lone pair", "H1"), ("H1-O1 bond", "O1")])],
        also=[(3, "Right. Bromide can do this too, but water is the stronger base, so this shows water.",
               [("Br1 lone pair", "H1"), ("H1-O1 bond", "O1")])],
        result="You made tert-butyl alcohol, bromide and hydronium.",
        makes=["CC(C)(C)O", "[Br-]", "[OH3+]"],
        poses=[  # C1 C2 C3 C4 Br1 H1 O1 O2
            [(-1.2, 1.1), (-.2, 1.1), (-.2, 2.1), (.8, 1.1), (-.2, .1), (2.1, -.6), (1.1, -.6), (.6, -2)],
            [(-1.066, .6), (-.2, 1.1), (-.2, 2.1), (.666, .6), (-1.6, -1.2), (.9, -.8), (-.1, -.8), (.6, -2)],
            [(-1.2, 1.1), (-.2, 1.1), (-.2, 2.1), (.8, 1.1), (-1.6, -1.2), (.666, -.4), (-.2, .1), (.6, -2)],
            [(-1.2, 1.1), (-.2, 1.1), (-.2, 2.1), (.8, 1.1), (-1.6, -1.2), (.6, -1), (-.2, .1), (.6, -2)]],
    ),
    dict(
        chapter="alcohols", id="alcohol", title="Alcohol to alkyl bromide", task="Swap the OH group for bromide by SN1.",
        reagents="HBr", reactants=["CC(C)(C)O", "[H]Br"],
        ask=["Turn OH into a good leaving group.", "Let it leave.", "Finish the substitution."],
        steps=[("The oxygen picks up a hydrogen, which turns OH into a good leaving group.",
                [("O1 lone pair", "H1"), ("H1-Br1 bond", "Br1")]),
               ("Water leaves, and a carbocation is left behind.", [("C2-O1 bond", "O1")]),
               ("Bromide attacks the carbocation.", [("Br1 lone pair", "C2")])],
        result="You made tert-butyl bromide and water.",
        makes=["CC(C)(C)Br", "O"],
        poses=[  # C1 C2 C3 C4 O1 H1 Br1
            [(-1.2, 1), (-.2, 1), (-.2, 2), (.8, 1), (-.2, 0), (.5, -1.2), (1.3, -1.8)],
            [(-1.2, 1), (-.2, 1), (-.2, 2), (.8, 1), (-.2, 0), (.666, -.5), (1.4, -1.8)],
            [(-1.066, .5), (-.2, 1), (-.2, 2), (.666, .5), (-1.5, -1.3), (-1, -2.166), (.4, -1)],
            [(-1.2, 1), (-.2, 1), (-.2, 2), (.8, 1), (-1.5, -1.3), (-1, -2.166), (-.2, 0)]],
    ),
    dict(
        chapter="elimination", id="e2", title="E2 elimination", task="Use hydroxide as a base to make propene.",
        reagents="NaOH, heat", reactants=["[OH-]", "[H]CC(C)Br"],
        steps=[("Three electron pairs move at once.",
                [("O1 lone pair", "H1"), ("H1-C1 bond", "C1-C2"), ("C2-Br1 bond", "Br1")])],
        result="You made propene, water and bromide.",
        makes=["C=CC", "O", "[Br-]"],
    ),
    dict(
        chapter="elimination", id="e1", title="E1 elimination", task="Make an alkene in two steps, with water as the base.",
        reagents="H₂O, heat", reactants=["[H]CC(C)(C)Br", "O"],
        steps=[("Bromide leaves first, and a carbocation is left behind.", [("C2-Br1 bond", "Br1")]),
               ("Water takes a hydrogen, and the C–H electrons make the double bond.",
                [("O1 lone pair", "H1"), ("H1-C1 bond", "C1-C2")])],
        result="You made 2-methylpropene, bromide and hydronium.",
        makes=["C=C(C)C", "[Br-]", "[OH3+]"],
        poses=[  # H1 C1 C2 C3 C4 Br1 O1
            [(-.94, -.32), (-.74, .66), (.2, 1), (.2, 2), (1.2, 1), (.2, 0), (-.8, -1.9)],
            [(-.666, -.5), (-.666, .5), (.2, 1), (.2, 2), (1.066, .5), (1.6, -1), (-.666, -1.9)],
            [(-.666, -1), (-.666, .5), (.2, 1), (.2, 2), (1.066, .5), (1.6, -1), (-.666, -2)]],
    ),
    dict(
        chapter="alkenes", id="hbr", title="Adding HBr to an alkene", task="Add H and Br across the double bond.",
        reagents="HBr", reactants=["CC(C)=C", "[H]Br"],
        steps=[("The alkene takes the hydrogen, leaving the more stable carbocation.",
                [("C2=C4 bond", "C4-H1"), ("H1-Br1 bond", "Br1")]),
               ("Bromide attacks the carbocation.", [("Br1 lone pair", "C2")])],
        result="You made tert-butyl bromide. Br is on the more substituted carbon (Markovnikov).",
        makes=["CC(C)(C)Br"],
    ),
    dict(
        chapter="alkenes", id="hydration", title="Acid-catalyzed hydration", task="Add water across the double bond.",
        reagents="H₂SO₄, H₂O", reactants=["CC(C)=C", "[H][OH2+]", "[H]O"],
        steps=[("The alkene takes a hydrogen from hydronium.",
                [("C2=C4 bond", "C4-H1"), ("H1-O1 bond", "O1")]),
               ("Water attacks the carbocation.", [("O2 lone pair", "C2")]),
               ("Another water takes the extra hydrogen, giving the acid back.",
                [("O1 lone pair", "H2"), ("H2-O2 bond", "O2")])],
        result="You made tert-butyl alcohol. The acid is a catalyst, so it comes back at the end.",
        makes=["CC(C)(C)O", "[OH3+]"],
    ),
    dict(
        chapter="alkenes", id="bromination", title="Alkene bromination", task="Add bromine across cyclohexene in two steps.",
        reagents="Br₂", reactants=["C1=CCCCC1", "BrBr"], carbons="lines",
        steps=[("The alkene attacks bromine and closes a bromonium ring.",
                [("C1=C2 bond", "C2-Br1"), ("Br1 lone pair", "C1"), ("Br1-Br2 bond", "Br2")]),
               ("Bromide opens the ring from the back.",
                [("Br2 lone pair", "C1"), ("C1-Br1 bond", "Br1")])],
        also=[(1, None, [("C1=C2 bond", "C1-Br1"), ("Br1 lone pair", "C2"), ("Br1-Br2 bond", "Br2")]),
              (1, "Right. Either bromine can react, and this shows the nearer one.",
               [("C1=C2 bond", "C2-Br2"), ("Br2 lone pair", "C1"), ("Br1-Br2 bond", "Br1")]),
              (1, "Right. Either bromine can react, and this shows the nearer one.",
               [("C1=C2 bond", "C1-Br2"), ("Br2 lone pair", "C2"), ("Br1-Br2 bond", "Br1")]),
              (2, "Right. Bromide can open either carbon. This shows the lower one, and the upper one "
                  "gives the mirror image.", [("Br2 lone pair", "C2"), ("C2-Br1 bond", "Br1")])],
        result="The two bromines end up on opposite faces (trans).",
        makes=["BrC1CCCCC1Br"],
    ),
    dict(
        chapter="conjugation", id="diels-alder", title="Diels-Alder reaction", task="Make a six-membered ring in one step.",
        reagents="Maleic anhydride, heat", reactants=["C=CC=C", "C1=CC(=O)OC1=O"], carbons="lines",
        steps=[("Three pairs of electrons move in a circle, and two new bonds form.",
                [("C1=C2 bond", "C2-C3"), ("C3=C4 bond", "C4-C5"), ("C5=C6 bond", "C6-C1")])],
        also=[(1, "Right. The arrows can go round either way.",
               [("C3=C4 bond", "C2-C3"), ("C1=C2 bond", "C1-C6"), ("C5=C6 bond", "C5-C4")])],
        result="You made a cyclohexene ring. The two hydrogens where the rings meet are cis.",
        makes=["O=C1OC(=O)C2CC=CCC12"],
    ),
    dict(
        chapter="carbonyls", id="nabh4", title="Ketone reduction", task="Turn acetone into an alcohol.",
        reagents="NaBH₄, MeOH", reactants=["[H][BH3-]", "CC(C)=O", "[H]OC"],
        steps=[("The B–H bond hands its hydrogen and both electrons to carbon.",
                [("B1-H1 bond", "H1-C2"), ("C2=O1 bond", "O1")]),
               ("The alkoxide takes a hydrogen from methanol.",
                [("O1 lone pair", "H2"), ("H2-O2 bond", "O2")])],
        result="You made propan-2-ol. Hydride adds first, and the O–H hydrogen comes from methanol.",
        makes=["CC(C)O", "B", "C[O-]"],
    ),
    dict(
        chapter="carbonyls", id="grignard", title="Grignard addition", task="Make tert-butyl alcohol from acetone.",
        reagents="1. MeMgBr  2. H₃O⁺", reactants=["C[Mg]Br", "CC(C)=O", "[H][OH2+]"], enter={3: 2},
        steps=[("The C–Mg electrons attack the carbonyl carbon.",
                [("C1-Mg1 bond", "C1-C3"), ("C3=O1 bond", "O1")]),
               ("Acid, added afterwards, gives the alkoxide its hydrogen.",
                [("O1 lone pair", "H1"), ("H1-O2 bond", "O2")])],
        result="You made tert-butyl alcohol. Acid must go in second, because it destroys a Grignard reagent.",
        makes=["CC(C)(C)O", "[Mg+]Br", "O"],
    ),
    dict(
        chapter="carbonyls", id="cyanohydrin", title="Cyanohydrin formation", task="Add HCN across acetone’s C=O bond.",
        reagents="NaCN, HCN", reactants=["[C-]#N", "CC(C)=O", "[H]C#N"],
        steps=[("Cyanide attacks through carbon.", [("C1 lone pair", "C3"), ("C3=O1 bond", "O1")]),
               ("The alkoxide takes a hydrogen from HCN, which makes new cyanide.",
                [("O1 lone pair", "H1"), ("H1-C5 bond", "C5")])],
        result="You made a cyanohydrin. Cyanide is given back, so it is a catalyst.",
        makes=["CC(C)(O)C#N", "[C-]#N"],
    ),
    dict(
        chapter="acids", id="acyl", title="Acyl substitution", task="Swap chloride for hydroxide in two steps.",
        reagents="NaOH", reactants=["[OH-]", "CC(=O)Cl"],
        steps=[("Hydroxide attacks the carbonyl carbon.", [("O1 lone pair", "C2"), ("C2=O2 bond", "O2")]),
               ("The C=O bond re-forms and chloride leaves.",
                [("O2 lone pair", "C2-O2"), ("C2-Cl1 bond", "Cl1")])],
        result="You made acetic acid and chloride. Extra base would then take the acid’s hydrogen.",
        makes=["CC(=O)O", "[Cl-]"],
    ),
    dict(
        chapter="acids", id="amide", title="Making an amide", task="Make acetamide from acetyl chloride and ammonia.",
        reagents="NH₃, 2 equivalents", reactants=["[H]N", "CC(=O)Cl", "N"],
        ask=["Attack the carbonyl.", "Push chloride out.", "Remove the extra hydrogen."],
        steps=[("Ammonia attacks the carbonyl carbon.", [("N1 lone pair", "C2"), ("C2=O1 bond", "O1")]),
               ("The C=O bond re-forms and chloride leaves.",
                [("O1 lone pair", "C2-O1"), ("C2-Cl1 bond", "Cl1")]),
               ("A second ammonia takes the extra hydrogen.",
                [("N2 lone pair", "H1"), ("H1-N1 bond", "N1")])],
        result="You made acetamide and ammonium chloride. That is why it takes two ammonias.",
        makes=["CC(N)=O", "[NH4+]", "[Cl-]"],
    ),
    dict(
        chapter="acids", id="saponification", title="Saponification", task="Break an ester apart with hydroxide.",
        reagents="NaOH, H₂O", reactants=["[H][O-]", "CC(=O)OC"],
        steps=[("Hydroxide attacks the carbonyl carbon.", [("O1 lone pair", "C2"), ("C2=O2 bond", "O2")]),
               ("The C=O bond re-forms and methoxide leaves.",
                [("O2 lone pair", "C2-O2"), ("C2-O3 bond", "O3")]),
               ("Methoxide takes the acid’s hydrogen, which can’t be undone easily.",
                [("O3 lone pair", "H1"), ("H1-O1 bond", "O1")])],
        result="You made acetate and methanol. The last step pulls the whole reaction forward.",
        makes=["CC(=O)[O-]", "CO"],
    ),
    dict(
        chapter="enolates", id="alkylation", title="Enolate alkylation", task="Add a methyl group beside acetone’s C=O bond.",
        reagents="1. LDA  2. MeI", reactants=["CC(C)[N-]C(C)C", "[H]CC(C)=O", "CI"], enter={3: 2}, carbons="lines",
        ask=["Make the enolate, with the charge on oxygen.", "Attack iodomethane through carbon."],
        steps=[("The strong base takes a hydrogen, and the charge ends up on oxygen.",
                [("N1 lone pair", "H1"), ("H1-C7 bond", "C7-C8"), ("C8=O1 bond", "O1")]),
               ("The enolate’s carbon attacks iodomethane.",
                [("O1 lone pair", "C8-O1"), ("C7=C8 bond", "C7-C10"), ("C10-I1 bond", "I1")])],
        result="You made butan-2-one, with a new carbon–carbon bond.",
        makes=["CCC(C)=O", "CC(C)NC(C)C", "[I-]"],
        poses=[  # C1 C2 C3 N1 C4 C5 C6 (LDA), H1 C7 C8 C9 O1 (acetone), C10 I1
            [*LDA, (-.134, .4), (-.134, 1.4), (-1, 1.9), (-1.866, 1.4), (-1, 2.9), (1.52, 2.35), (2.39, 2.85)],
            [*LDA, (-.134, 0), (-.134, 1.4), (-1, 1.9), (-1.866, 1.4), (-1, 2.9), (1.52, 2.35), (2.39, 2.85)],
            [*LDA, (-.134, 0), (-.134, 1.4), (-1, 1.9), (-1.866, 1.4), (-1, 2.9), (.732, 1.9), (2.2, 2.75)]],
    ),
    dict(
        chapter="enolates", id="aldol", title="Aldol addition", task="Join the enolate of acetone to benzaldehyde.",
        reagents="NaOH, H₂O", reactants=["CC(=O)[CH2-]", "O=Cc1ccccc1", "[H]O"], carbons="lines",
        steps=[("The enolate carbon attacks the aldehyde.",
                [("C3 lone pair", "C4"), ("C4=O2 bond", "O2")]),
               ("The alkoxide takes a hydrogen from water, which makes new hydroxide.",
                [("O2 lone pair", "H1"), ("H1-O3 bond", "O3")])],
        result="You made a new carbon–carbon bond. Heating it would then remove water.",
        makes=["CC(=O)CC(O)c1ccccc1", "[OH-]"],
    ),
    dict(
        chapter="aromatics", id="nitration", title="Nitration of benzene", task="Swap one ring hydrogen for a nitro group.",
        reagents="HNO₃, H₂SO₄", reactants=["[H]c1ccccc1", "O=[N+]=O", "O"], carbons="lines",
        steps=[("The ring attacks the nitronium ion that the acids make.",
                [("C1=C2 bond", "C1-N1"), ("N1=O1 bond", "O1")]),
               ("Water takes the hydrogen, and the ring is aromatic again.",
                [("O3 lone pair", "H1"), ("H1-C1 bond", "C1-C2")])],
        result="You made nitrobenzene.",
        makes=["O=[N+]([O-])c1ccccc1", "[OH3+]"],
    ),
]
