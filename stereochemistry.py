"""Problems for Stereochemistry. They work as in questions.py and alkanes.py.

``apart=True`` writes "and" between the drawings instead of a plus sign, for two molecules to compare.
"""
from basics import count
from figures import Drawn, Fischer

R_OL, S_OL = "CC[C@@H](C)O", "CC[C@H](C)O"
R_TOS, S_ACETATE = "CC[C@@H](C)OS(=O)(=O)c1ccc(C)cc1", "CC[C@H](C)OC(C)=O"
S_CL, R_CL = "CC[C@H](C)Cl", "CC[C@@H](C)Cl"
MESO_BR, RACEMIC_BR = "C[C@H](Br)[C@@H](C)Br", "C[C@@H](Br)[C@@H](C)Br.C[C@H](Br)[C@H](C)Br"


def pick(options, right, **why):
    """Fixed choices, with a reason for each wrong one."""
    return [(o, None if o == right else why[o.split()[-1]]) for o in options]


def r_or_s(right, wrong):
    return [(x, None if x == right else wrong) for x in "RS"]


def e_or_z(right, wrong):
    return [(x, None if x == right else wrong) for x in "EZ"]


RELATED = ["The same molecule", "Enantiomers", "Diastereomers", "Constitutional isomers"]

STEREO = [
    # Concepts: finding and naming stereocenters
    dict(chapter="stereochemistry", kind="concept", id="find-stereocenters", title="Find the stereocenters", parts=[
        dict(ask="Tap every stereocenter.", tap="CC[CH:1](C)O", every="stereocenter",
             because="This carbon holds four different groups: OH, CH₂CH₃, CH₃ and a hydrogen that isn’t drawn."),
        dict(ask="Tap every stereocenter.", tap="C=C[CH:1](O)C(C)(C)CO", every="stereocenter",
             because="Only this carbon holds four different groups. The one next to it has two CH₃ groups, and the others have double bonds or extra hydrogens."),
        dict(ask="This is menthol, from mint. Tap every stereocenter.", tap="CC(C)[CH:1]1CC[CH:1](C)C[CH:1]1O", every="stereocenter",
             because="For a carbon in a ring, compare the two ways around the ring. If they differ, they count as two different groups."),
        dict(ask="This is glucose. Tap every stereocenter.", tap="OC[CH:1]1O[CH:1](O)[CH:1](O)[CH:1](O)[CH:1]1O", every="stereocenter",
             because="All five ring carbons are stereocenters. The CH₂OH carbon isn’t one, because it has two hydrogens."),
    ]),
    dict(chapter="stereochemistry", kind="concept", id="chiral-or-not", title="Chiral or not?", parts=[
        dict(ask="Which one is chiral?", drawn=True, fact=("chiral",),
             choices=[(R_OL, None), ("CC(C)O", "The middle carbon holds two CH₃ groups, so it has only three different groups."),
                      ("CCC(O)CC", "The middle carbon holds two identical CH₂CH₃ groups."), ("OC1CCCCC1", "Both ways around the ring are the same, so the carbon with the OH isn’t a stereocenter.")],
             because="It has one stereocenter, and a molecule with exactly one stereocenter is always chiral. It can’t be placed on top of its mirror image."),
        dict(ask="Which one is achiral?", drawn=True, fact=("achiral",),
             choices=[("C[C@H]1CC[C@@H](C)CC1", None), ("C[C@@H]1CCCC[C@H]1C", "No mirror plane cuts this ring into two matching halves, because one CH₃ points forward and the other points back."),
                      ("C[C@H]1CCC[C@H](C)C1", "No mirror plane cuts this ring into two matching halves, because one CH₃ points forward and the other points back."),
                      ("C[C@H]1CCC(C)(C)C1", "It has one stereocenter, so it must be chiral.")],
             because="A mirror plane runs through both CH₃ groups and cuts the molecule into two matching halves. A molecule with a mirror plane is never chiral."),
    ]),
    dict(chapter="stereochemistry", kind="concept", id="priorities", title="Which group comes first?", parts=[
        dict(ask="These four groups are on one stereocenter. Which has the highest priority?", fact=("highest priority", ["O", "C=O", "CO", "[H]"]),
             choices=[("–OH", None), ("–CHO", "Look only at the first atom. Here it is carbon, and another group starts with a heavier atom."),
                      ("–CH₂OH", "Look only at the first atom. Here it is carbon, and another group starts with a heavier atom."), ("–H", "Hydrogen has the lowest atomic number, so it always comes last.")],
             because="Compare the atoms attached directly to the stereocenter. The highest atomic number wins, and oxygen (8) beats carbon (6) and hydrogen (1)."),
        dict(ask="All four start with a carbon. Which has the highest priority?", fact=("highest priority", ["C=C", "C(C)C", "CC", "C"]),
             choices=[("–CH=CH₂", None), ("–CH(CH₃)₂", "It is close: both carbons count as holding C, C and H. Go one step further out."),
                      ("–CH₂CH₃", "Its first carbon holds only one other carbon."), ("–CH₃", "Its carbon holds only hydrogens.")],
             because="A double bond counts as two bonds to carbon, so –CH=CH₂ ties with –CH(CH₃)₂ at the first carbon. One step further out, it wins."),
        dict(ask="Which of these has the highest priority?", fact=("highest priority", ["CCl", "C(C)(C)C", "CO", "C=O"]),
             choices=[("–CH₂Cl", None), ("–C(CH₃)₃", "Its carbon holds three carbons, but size doesn’t matter. Look for the heaviest single atom."),
                      ("–CH₂OH", "Its carbon holds an oxygen. One of these holds something heavier."), ("–CHO", "Its carbon holds oxygen twice, but one of these holds something heavier.")],
             because="Compare what the first carbons hold, heaviest atom first. One chlorine beats any number of oxygens or carbons."),
    ]),
    dict(chapter="stereochemistry", kind="concept", id="r-or-s", title="R or S?", parts=[
        dict(ask="Is this stereocenter R or S?", show=[Drawn("[H][C@](F)(Cl)Br", hydrogens=True)], fact=("R or S", "[H][C@](F)(Cl)Br"), fixed=True,
             choices=r_or_s("S", "The order is Br, Cl, F, H. The H already points away from you, so trace Br, Cl, F just as you see them."),
             because="The hydrogen points away from you. Going from Br to Cl to F, you turn counterclockwise, so it is S."),
        dict(ask="Is this stereocenter R or S?", show=[Drawn("[H][C@](C)(O)C(=O)O", hydrogens=True)], fact=("R or S", "[H][C@](C)(O)C(=O)O"), fixed=True,
             choices=r_or_s("R", "The hydrogen points toward you here, so you are looking from the wrong side. Trace the other three, then reverse the answer."),
             because="The order is OH, COOH, CH₃. That turns counterclockwise as you see it, but the hydrogen points toward you, so the real answer is the opposite: R."),
        dict(ask="Is this stereocenter R or S?", show=["CC[C@H](C)O"], fact=("R or S", "CC[C@H](C)O"), fixed=True,
             choices=r_or_s("S", "The order is OH, CH₂CH₃, CH₃. Then ask where the hydrogen is: it isn’t drawn, but it is always opposite the wedge or dash."),
             because="The order is OH, CH₂CH₃, CH₃, and last the hydrogen, which isn’t drawn. It is always on the side opposite the wedge or dash."),
        dict(ask="Is this stereocenter R or S?", show=["C[C@@H]1CCCC(=O)C1"], fact=("R or S", "C[C@@H]1CCCC(=O)C1"), fixed=True,
             choices=r_or_s("R", "Compare the two ways around the ring. The way that reaches C=O first has the higher priority."),
             because="Both ring neighbors are CH₂, so go one step further. The way toward C=O reaches oxygen first, so it wins. Then comes the other way, then CH₃."),
    ]),
    dict(chapter="stereochemistry", kind="concept", id="e-or-z-names", title="E or Z?", parts=[
        dict(ask="Is this double bond E or Z?", show=["C/C=C(\\C)CC"], fact=("E or Z", "C/C=C(\\C)CC"), fixed=True,
             choices=e_or_z("E", "Pick a winner on each carbon: CH₃ beats H on one, and CH₂CH₃ beats CH₃ on the other. Are the winners on the same side?"),
             because="On one carbon CH₃ beats H, and on the other CH₂CH₃ beats CH₃. The two winners are on opposite sides."),
        dict(ask="Is this double bond E or Z?", show=["C/C(Cl)=C(\\C)Br"], fact=("E or Z", "C/C(Cl)=C(\\C)Br"), fixed=True,
             choices=e_or_z("Z", "Pick a winner on each carbon by atomic number: Cl beats CH₃, and Br beats CH₃. Are the winners on the same side?"),
             because="Cl wins on one carbon and Br wins on the other. They are on the same side. Z is for the German zusammen, which means together."),
        dict(ask="Is this double bond E or Z?", show=["CC/C(=C\\C=O)CO"], fact=("E or Z", "CC/C(=C\\C=O)CO"), fixed=True,
             choices=e_or_z("E", "CHO beats H on one carbon. On the other, compare CH₂OH with CH₂CH₃: oxygen beats carbon."),
             because="On one carbon CHO beats H. On the other CH₂OH beats CH₂CH₃, because oxygen beats carbon. The two winners are on opposite sides."),
    ]),

    # Concepts: comparing molecules
    dict(chapter="stereochemistry", kind="concept", id="how-related", title="How are they related?", parts=[
        dict(ask="How are these two related?", show=[R_OL, S_OL], apart=True, fact=("relationship", R_OL, S_OL),
             choices=pick(RELATED, "Enantiomers", molecule="The OH points toward you in one and away from you in the other.",
                          Diastereomers="There is only one stereocenter, and it is opposite. That makes them mirror images.", isomers="The atoms are connected in the same way. Only the arrangement in space differs."), fixed=True,
             because="Every stereocenter is opposite, so they are mirror images that don’t match."),
        dict(ask="How are these two related?", show=[R_OL, "CC(C)CO"], apart=True, fact=("relationship", R_OL, "CC(C)CO"),
             choices=pick(RELATED, "Constitutional isomers", molecule="One has a straight chain and the other has a branch.", Enantiomers="Mirror images have their atoms connected in the same way, and these don’t.",
                          Diastereomers="Stereoisomers have their atoms connected in the same way, and these don’t."), fixed=True,
             because="They have the same formula, C₄H₁₀O, but the atoms are connected in a different order."),
        dict(ask="How are these two related?", show=["C[C@@H](O)[C@@H](C)Br", "C[C@H](O)[C@@H](C)Br"], apart=True, fact=("relationship", "C[C@@H](O)[C@@H](C)Br", "C[C@H](O)[C@@H](C)Br"),
             choices=pick(RELATED, "Diastereomers", molecule="One of the two stereocenters is different.", Enantiomers="In the mirror image, both stereocenters would be opposite. Here only one is.",
                          isomers="The atoms are connected in the same way. Only the arrangement in space differs."), fixed=True,
             because="One stereocenter is the same and the other is opposite. Stereoisomers that aren’t mirror images are diastereomers."),
        dict(ask="How are these two related?", show=["C[C@H]1CC[C@@H](C)CC1", "C[C@H]1CC[C@H](C)CC1"], apart=True, fact=("relationship", "C[C@H]1CC[C@@H](C)CC1", "C[C@H]1CC[C@H](C)CC1"),
             choices=pick(RELATED, "Diastereomers", molecule="One is cis and the other is trans. A ring can’t turn to change that.", Enantiomers="Each of them has a mirror plane, so each is the same as its own mirror image.",
                          isomers="The atoms are connected in the same way. Only the arrangement in space differs."), fixed=True,
             because="One is cis and the other is trans. They are stereoisomers but not mirror images, so they are diastereomers."),
    ]),
    dict(chapter="stereochemistry", kind="concept", id="turned-around", title="Turned around", parts=[
        dict(ask="Is this the same molecule twice, or a pair of mirror images?", show=[Drawn(R_CL), Drawn(R_CL, over=True)], apart=True, fact=("relationship", R_CL, R_CL), fixed=True,
             choices=[("The same molecule", None), ("Enantiomers", "Turn one drawing over like a pancake. Left and right swap, and a wedge becomes a dash.")],
             because="The second drawing is the first one turned over. That swaps left and right, and it also turns wedges into dashes. Both are R."),
        dict(ask="And these two?", show=[Drawn(R_CL), Drawn(S_CL, turn=180)], apart=True, fact=("relationship", R_CL, S_CL), fixed=True,
             choices=[("The same molecule", "Turn one drawing upside down, flat on the page. Wedges stay wedges when you do that."), ("Enantiomers", None)],
             because="Turning a drawing flat on the page never changes a wedge into a dash. Here it did change, so one is R and the other is S."),
        dict(ask="And these two?", show=[Drawn("C[C@H](O)C(=O)O"), Drawn("C[C@H](O)C(=O)O", over=True, turn=-60)], apart=True, fact=("relationship", "C[C@H](O)C(=O)O", "C[C@H](O)C(=O)O"), fixed=True,
             choices=[("The same molecule", None), ("Enantiomers", "When it is hard to picture, name both stereocenters. If the letters match, it is the same molecule.")],
             because="Both are S. Finding R or S for each drawing is the safest way to compare them."),
    ]),
    dict(chapter="stereochemistry", kind="concept", id="find-meso", title="Find the meso compound", parts=[
        dict(ask="Which one is meso?", drawn=True, fact=("meso",),
             choices=[(MESO_BR, None), ("C[C@@H](Br)[C@@H](C)Br", "Both stereocenters are R, so the two halves aren’t mirror images of each other."),
                      ("C[C@H](Cl)[C@@H](C)Br", "One half has Cl and the other has Br, so the halves can never match."), ("CC[C@@H](C)Br", "With only one stereocenter, it is always chiral.")],
             because="One stereocenter is R, the other is S, and they hold the same groups. Each half is the mirror image of the other, so the molecule as a whole is achiral."),
        dict(ask="Which one is meso?", drawn=True, fact=("meso",),
             choices=[("O[C@@H]1CCC[C@@H]1O", None), ("O[C@@H]1CCC[C@H]1O", "One OH points forward and the other points back, so the two halves don’t match."),
                      ("C[C@H]1CCC[C@H]1O", "One half has CH₃ and the other has OH, so the halves can never match.")],
             because="Both OH groups are on the same face, so a mirror plane cuts the ring into two matching halves."),
        dict(ask="Which one is meso?", drawn=True, fact=("meso",),
             choices=[(Fischer("COOH", [("H", "OH"), ("H", "OH")], "COOH"), None), (Fischer("COOH", [("H", "OH"), ("OH", "H")], "COOH"), "The OH groups are on opposite sides, so the top half doesn’t match the bottom half."),
                      (Fischer("CHO", [("H", "OH"), ("H", "OH")], "CH₂OH"), "The top has CHO and the bottom has CH₂OH, so the halves can never match.")],
             because="In a Fischer projection you can see it at once: the top half is the mirror image of the bottom half. This is meso-tartaric acid."),
    ]),
    dict(chapter="stereochemistry", kind="concept", id="how-many-stereoisomers", title="How many stereoisomers?", parts=[
        dict(ask="How many stereoisomers does this have in total?", show=["CC(Br)C(Cl)C"], fact=("stereoisomers", "CC(Br)C(Cl)C"), fixed=True,
             choices=count(4, 1, 4, n1="Nothing is fixed in this drawing. Each stereocenter can be R or S.", n2="There are two stereocenters, and each can be R or S.",
                           n3="That happens when one of them is meso. Here the two halves are different."),
             because="Two stereocenters give 2 × 2 = 4: RR, SS, RS and SR."),
        dict(ask="And this one?", show=["CC(Br)C(Br)C"], fact=("stereoisomers", "CC(Br)C(Br)C"), fixed=True,
             choices=count(3, 1, 4, n1="Each stereocenter can be R or S.", n2="RR and SS are a pair of enantiomers, but there is one more.", n4="The two halves are the same, so RS and SR are the same molecule."),
             because="RR and SS are enantiomers. RS and SR are one and the same meso compound, so the total is 3 and not 4."),
        dict(ask="This drawing shows one stereoisomer of pent-3-en-2-ol. How many are there in total?", show=["C/C=C/[C@@H](C)O"], fact=("stereoisomers", "C/C=C/[C@@H](C)O"), fixed=True,
             choices=count(4, 1, 4, n1="Look for a stereocenter, and for a double bond that can be E or Z.", n2="You may have counted only the stereocenter or only the double bond. It has both.",
                           n3="Nothing here can be meso, so no two of them are the same."),
             because="The stereocenter can be R or S, and the double bond can be E or Z: 2 × 2 = 4."),
        dict(ask="And this one?", show=["CC1CCC(C)CC1"], fact=("stereoisomers", "CC1CCC(C)CC1"), fixed=True,
             choices=count(2, 1, 4, n1="The two CH₃ groups can be on the same face or on opposite faces.", n3="Neither the cis nor the trans isomer is chiral, so there are no extra mirror images.",
                           n4="Neither the cis nor the trans isomer is chiral, so there are no extra mirror images."),
             because="Cis and trans, and that is all. Both have a mirror plane through the two CH₃ groups."),
    ]),
    dict(chapter="stereochemistry", kind="concept", id="fischer", title="Fischer projections", parts=[
        dict(ask="Which Fischer projection shows this molecule?", show=["O=C[C@H](O)CO"], drawn=True, fact=("same molecule",), labels={"O=C[C@H](O)CO": "R"},
             choices=[(Fischer("CHO", [("H", "OH")], "CH₂OH"), None), (Fischer("CHO", [("OH", "H")], "CH₂OH"), "This is the mirror image. Find R or S for both to check."),
                      (Fischer("CH₂OH", [("H", "OH")], "CHO"), "CHO and CH₂OH have swapped places, and that makes the mirror image.")],
             because="In a Fischer projection, the horizontal bonds point toward you and the vertical bonds point away. This is (R)-glyceraldehyde, also called D-glyceraldehyde."),
        dict(ask="Is this stereocenter R or S?", show=[Fischer("COOH", [("NH₂", "H")], "CH₃")], fact=("R or S", Fischer("COOH", [("NH₂", "H")], "CH₃")), fixed=True,
             choices=r_or_s("S", "The hydrogen is on a horizontal bond, so it points toward you. Trace the other three, then reverse the answer."),
             because="The order is NH₂, COOH, CH₃. That turns clockwise, but the hydrogen points toward you, so the answer is the opposite: S. This is alanine as it is found in proteins."),
        dict(ask="Which Fischer projection shows this molecule?", show=["O=C(O)[C@H](O)[C@@H](O)C(=O)O"], drawn=True, fact=("same molecule",), labels={"O=C(O)[C@H](O)[C@@H](O)C(=O)O": "R"},
             choices=[(Fischer("COOH", [("H", "OH"), ("OH", "H")], "COOH"), None), (Fischer("COOH", [("OH", "H"), ("H", "OH")], "COOH"), "This is the mirror image. Both stereocenters are S here."),
                      (Fischer("COOH", [("H", "OH"), ("H", "OH")], "COOH"), "This is the meso compound. One stereocenter is R and the other is S.")],
             because="Both stereocenters are R. When it is hard to picture the turn, find R or S for each stereocenter in both drawings and compare."),
    ]),
    dict(chapter="stereochemistry", kind="concept", id="measure-mixture", title="Measuring enantiomers", parts=[
        dict(ask="What is different about two enantiomers?",
             choices=[("The way they rotate polarized light", None), ("Their boiling points", "Mirror images attract their own kind equally strongly, so they boil at the same temperature."),
                      ("How well they dissolve in water", "Water is achiral, so it treats mirror images the same."), ("Their pKa values in water", "Water is achiral, so it treats mirror images the same.")],
             because="They rotate it by the same amount in opposite directions. Enantiomers also behave differently with other chiral things, such as the enzymes in your body."),
        dict(ask="A compound is R. Which way does it rotate polarized light?",
             choices=[("You can’t tell without measuring it", None), ("To the right (+)", "R describes how the groups are arranged. It doesn’t tell you about rotation."),
                      ("To the left (–)", "R describes how the groups are arranged. It doesn’t tell you about rotation."), ("It doesn’t rotate it", "A pure chiral compound does rotate polarized light.")],
             because="R and S come from naming rules, and + and – come from an experiment. Some R compounds are + and others are –."),
        dict(ask="A sample is 75% R and 25% S. What is its enantiomeric excess?", fixed=True, fact=("excess", 75, 25),
             choices=[("25%", "That is how much S there is."), ("50%", None), ("75%", "That is how much R there is. Subtract the S."), ("100%", "That would be pure R, with no S at all.")],
             because="Subtract the smaller amount from the larger one: 75 – 25 = 50. The rest is an equal mix, whose rotations cancel."),
        dict(ask="The pure (+) enantiomer has a specific rotation of +24°. A mixture of both enantiomers has +12°. How much of the mixture is (+)?", fixed=True, fact=("share from rotation", 24, 12),
             choices=[("25%", "Then there would be more of the other enantiomer, and the rotation would be negative."), ("50%", "Then the two would cancel, and the rotation would be zero."), ("75%", None),
                      ("100%", "Then the rotation would be +24°.")],
             because="12 out of 24 is an enantiomeric excess of 50%. The other 50% is an equal mix, and half of that is (+) too: 50 + 25 = 75."),
    ]),

    # Reagents
    dict(chapter="stereochemistry", kind="reagent", id="keep-or-flip", title="Keep it or flip it", parts=[
        dict(ask="The stereocenter keeps its arrangement. Which reagents do this?", show=[R_OL], over="?", to=R_TOS, rule="tosylate", labels={R_OL: "R", R_TOS: "R"},
             choices=[("TsCl, pyridine", None), ("NaOTs", "OH⁻ is a poor leaving group, so nothing would push it out."), ("TsOH, heat", "Strong acid and heat would remove water and make an alkene."),
                      ("NaOH, then TsOH", "TsOH would only give the oxygen its hydrogen back.")],
             because="The oxygen attacks sulfur, so the C–O bond never breaks. If no bond to the stereocenter breaks, its arrangement can’t change."),
        dict(ask="Now the stereocenter flips. Which reagents do this?", show=[R_OL], over="?", to=S_CL, rule="alcohol to chloride", labels={R_OL: "R", S_CL: "S"},
             choices=[("SOCl₂, pyridine", None), ("NaCl", "OH⁻ is a poor leaving group, so chloride can’t push it out."), ("TsCl, pyridine", "This stops at the tosylate, and the stereocenter stays as it was."),
                      ("Cl₂, light", "This swaps hydrogens for chlorine. It doesn’t replace an OH.")],
             because="SOCl₂ turns OH into a good leaving group, and then chloride attacks from the back (SN2)."),
    ]),
    dict(chapter="stereochemistry", kind="reagent", id="two-diols", title="Cis or trans diol", parts=[
        dict(ask="Which reagents make the trans diol?", show=["C1=CCCC1"], over="?", to="O[C@@H]1CCC[C@H]1O", rule="diol", labels={"O[C@@H]1CCC[C@H]1O": "trans"},
             choices=[("1. mCPBA  2. H₃O⁺", None), ("OsO₄ (cat.), NMO", "This adds both OH groups to the same face, so it makes the cis diol."), ("H₂O, H₂SO₄", "This adds only one OH."),
                      ("1. BH₃  2. H₂O₂, NaOH", "This adds only one OH.")],
             because="mCPBA makes an epoxide, and water then opens it from the back. The product is racemic, and one enantiomer is drawn here."),
        dict(ask="Which reagents make the cis diol?", show=["C1=CCCC1"], over="?", to="O[C@@H]1CCC[C@@H]1O", rule="diol", labels={"O[C@@H]1CCC[C@@H]1O": "cis"}, fact=("adds", "C1=CCCC1", "O", "O", "syn"),
             choices=[("OsO₄ (cat.), NMO", None), ("1. mCPBA  2. H₃O⁺", "Water opens the epoxide from the back, so this makes the trans diol."), ("1. O₃  2. Me₂S", "This cuts the double bond and opens the ring."),
                      ("H₂O, H₂SO₄", "This adds only one OH.")],
             because="Osmium holds both oxygens, so it delivers them to the same face at the same time. This diol is meso, so there is only one product."),
    ]),
    dict(chapter="stereochemistry", kind="reagent", id="separate-enantiomers", title="Separate two enantiomers", parts=[
        dict(ask="You have an equal mix of the R and S forms of this acid. What do you add to separate them?", show=["CC(C(=O)O)c1ccccc1"],
             choices=[("One pure enantiomer of an amine", None), ("An equal mix of both enantiomers of an amine", "Then every salt would come with its mirror image, and you would be back where you started."),
                      ("NaOH", "This makes two salts that are mirror images, so they still behave the same."), ("Nothing: distill them", "Enantiomers boil at the same temperature.")],
             because="You need something that is chiral itself. Each enantiomer of the acid forms a salt with the same amine."),
        dict(ask="Why can the two salts be separated?",
             choices=[("They are diastereomers", None), ("They are enantiomers", "In a pair of enantiomers, the amine would be opposite too. Here both salts contain the same amine."),
                      ("They have different formulas", "Both salts are made of the same acid and the same amine, so the formulas match."), ("One of them is achiral", "Both contain a pure chiral amine, so both are chiral.")],
             because="The salts are R,R and S,R. They aren’t mirror images, so they differ in solubility, and one crystallizes first."),
        dict(ask="You have pure crystals of one salt. How do you get the acid back?",
             choices=[("Add HCl", None), ("Add NaOH", "This frees the amine, but the acid stays charged."), ("Heat it strongly", "This could make an amide, which is harder to take apart."), ("Add more of the amine", "The acid would stay in its charged form.")],
             because="HCl gives the acid its hydrogen back and keeps the amine in the water as a salt."),
    ]),

    # Products
    dict(chapter="stereochemistry", kind="product", id="bromine-stereo", title="Bromine and two alkenes", parts=[
        dict(ask="What does the trans alkene give?", show=["C/C=C/C"], over="Br₂", to="?", drawn=True, rule="add Br2", fact=("adds", "C/C=C/C", "Br", "Br", "anti"), labels={"C/C=C/C": "trans"},
             choices=[(MESO_BR, None), (RACEMIC_BR, "This pair would need both bromines to add to the same face. Bromine adds to opposite faces."), ("CCC(C)Br", "Br₂ adds two bromines, one to each carbon.")],
             because="The bromines add to opposite faces (anti). From the trans alkene, that gives the meso compound."),
        dict(ask="What does the cis alkene give?", show=["C/C=C\\C"], over="Br₂", to="?", drawn=True, rule="add Br2", fact=("adds", "C/C=C\\C", "Br", "Br", "anti"), labels={"C/C=C\\C": "cis"},
             choices=[(RACEMIC_BR, None), (MESO_BR, "This would need both bromines to add to the same face. Bromine adds to opposite faces."), ("CCC(C)Br", "Br₂ adds two bromines, one to each carbon.")],
             because="Anti addition to the cis alkene gives R,R and S,S in equal amounts, because bromide can open the bromonium ring at either carbon."),
    ]),
    dict(chapter="stereochemistry", kind="product", id="hydrogen-stereo", title="Hydrogen on a ring", parts=[dict(
        ask="What is the product?", show=["CC1=C(C)CCC1"], over="H₂, Pd/C", to="?", drawn=True, rule="hydrogenate", fact=("adds", "CC1=C(C)CCC1", "H", "H", "syn"),
        labels={"C[C@@H]1CCC[C@@H]1C": "cis", "C[C@@H]1CCC[C@H]1C": "trans"},
        choices=[("C[C@@H]1CCC[C@@H]1C", None), ("C[C@@H]1CCC[C@H]1C", "This would need the hydrogens to add to opposite faces."), ("CC1CCCC1", "Nothing here removes a CH₃.")],
        because="Both hydrogens come from the metal surface, so they add to the same face (syn). That pushes both CH₃ groups to the other face, and they end up cis.")]),
    dict(chapter="stereochemistry", kind="product", id="new-stereocenter", title="Make a new stereocenter", parts=[
        dict(ask="What do you get?", show=["CCC(C)=O"], over="1. NaBH₄  2. H₃O⁺", to="?", drawn=True, rule="reduce C=O", fact=("racemic",), labels={R_OL: "R", S_OL: "S"},
             choices=[(R_OL + "." + S_OL, None), (R_OL, "This is only R. Nothing in the flask prefers one side of the flat C=O."), (S_OL, "This is only S. Nothing in the flask prefers one side of the flat C=O.")],
             because="Hydride reaches the flat C=O equally well from both sides, so you get equal amounts of R and S. With nothing chiral in the flask, you can only make achiral or racemic products."),
        dict(ask="This ketone already has a stereocenter. What do you get now?", show=["CC[C@H](C)C(C)=O"], over="1. NaBH₄  2. H₃O⁺", to="?",
             choices=[("Two diastereomers, in unequal amounts", None), ("Two enantiomers, in equal amounts", "The old stereocenter doesn’t change, so the two products can’t be mirror images."),
                      ("Two constitutional isomers", "Hydride always adds to the carbon of the C=O, so the atoms are connected in the same way."), ("A meso compound", "The two ends of this molecule are different, so it can’t be meso.")],
             because="The new stereocenter can be R or S while the old one stays the same. The old one also makes one side of the C=O more crowded, so one product wins."),
    ]),
    dict(chapter="stereochemistry", kind="product", id="one-center-flips", title="Two stereocenters, one reaction", parts=[dict(
        ask="What is the main product?", show=["CC[C@@H](C)[C@@H](C)Br"], over="NaSH, DMF", to="?", drawn=True,
        proof=(["[SH-]", "CC[C@@H](C)[C@@H](C)Br"], [[("S1 lone pair", "C5"), ("C5-Br1 bond", "Br1")]]),
        choices=[("CC[C@@H](C)[C@H](C)S", None), ("CC[C@@H](C)[C@@H](C)S", "Neither stereocenter has changed. SN2 flips the carbon where it happens."),
                 ("CC[C@H](C)[C@H](C)S", "Both stereocenters have changed. The one with the CH₃ takes no part in the reaction.")],
        because="SN2 flips the carbon that held bromine. No bond to the other stereocenter breaks, so that one stays as it was.")]),

    # Synthesis
    dict(chapter="stereochemistry", kind="synthesis", id="flip-an-alcohol", title="Turn R into S", parts=[
        dict(ask="This turns an alcohol into its mirror image in three steps. What goes first?", show=[R_OL], over="1. ?  2. ?  3. ?", to=S_OL, rule="tosylate", answer=R_TOS, labels={R_OL: "R", S_OL: "S"},
             choices=[("TsCl, pyridine", None), ("NaOH", "OH⁻ is a poor leaving group, so another OH⁻ can’t push it out."), ("H₂SO₄, heat", "This would remove water and make an alkene."), ("PCC, CH₂Cl₂", "This would make a ketone. Reducing it gives both R and S.")],
             because="Make the OH into a good leaving group first. The C–O bond isn’t broken, so the stereocenter is still R."),
        dict(ask="Now you have the tosylate. What goes second?", show=[R_TOS], over="1. ?  2. ?", to=S_OL, rule="acetate", answer=S_ACETATE, labels={R_TOS: "R", S_ACETATE: "S"},
             proof=(["CC(=O)[O-]", R_TOS], [[("O2 lone pair", "C5"), ("C5-O3 bond", "O3")]]),
             choices=[("CH₃CO₂Na, DMF", None), ("CH₃CO₂H", "The neutral acid is a poor nucleophile."), ("KOtBu", "This is a strong, bulky base, so it would make an alkene."), ("NaBr, DMF", "This flips the carbon, but the next step would flip it back again.")],
             because="Acetate attacks from the back and flips the stereocenter. It is a much weaker base than hydroxide, so there is less E2 on this secondary carbon."),
        dict(ask="Now you have the S ester. What goes last?", show=[S_ACETATE], over="?", to=S_OL, rule="saponify", labels={S_ACETATE: "S", S_OL: "S"},
             choices=[("NaOH, H₂O", None), ("TsCl, pyridine", "This needs a free OH."), ("PCC, CH₂Cl₂", "This oxidizes alcohols. It does nothing to an ester."), ("NaCl", "Chloride is too weak a nucleophile to attack an ester.")],
             because="Hydroxide attacks the C=O of the ester, and the alcohol leaves. No bond to the stereocenter breaks, so it stays S."),
    ]),
    dict(chapter="stereochemistry", kind="synthesis", id="alkyne-to-meso", title="Aim for the meso compound", parts=[
        dict(ask="This takes two steps, and the product must be meso. What goes first?", show=["CC#CC"], over="1. ?  2. ?", to=MESO_BR, rule="half hydrogenate", answer="C/C=C/C", labels={"C/C=C/C": "trans"},
             choices=[("Na, NH₃", None), ("H₂, Lindlar’s catalyst", "This makes the cis alkene. Br₂ would then give the pair of enantiomers, not the meso compound."), ("H₂, Pd/C", "This goes all the way to butane, which has no double bond left."),
                      ("NaNH₂", "This alkyne has no hydrogen on its triple bond to take.")],
             because="Work backward. Bromine adds anti, so you need the trans alkene to get the meso compound, and sodium in ammonia makes the trans alkene."),
        dict(ask="Now you have the trans alkene. What goes second?", show=["C/C=C/C"], over="?", to=MESO_BR, rule="add Br2", fact=("adds", "C/C=C/C", "Br", "Br", "anti"),
             choices=[("Br₂", None), ("HBr", "This adds only one bromine."), ("Br₂, H₂O", "Water would open the bromonium ring, so you would get one Br and one OH."), ("NBS, light", "This puts one bromine next to the double bond instead of adding to it.")],
             because="Bromide opens the bromonium ring from the back, so the two bromines end up anti."),
    ]),
]
