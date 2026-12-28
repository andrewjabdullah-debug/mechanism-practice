"""Problems for Alkanes and cycloalkanes.

They work as in questions.py, with two more kinds of part, which are answered on the drawing:

  tap    a SMILES in which :1 marks every right carbon, or a Chair whose right bonds are listed in
         ``right`` as (carbon, "up" or "down").
  turn   a Newman projection whose back carbon can be turned. ``start`` is where it begins, and
         ``right`` lists the right angles.
  every  what to look for. shapes.py works out which places are right, and why the others are not.
  one    True if one right place is enough.

Chairs, Newman projections and Fischer projections come from figures.py.
"""
from basics import count
from figures import Chair, Drawn, Newman

ME, ET, IPR, TBU = "CH₃", "CH₂CH₃", "CH(CH₃)₂", "C(CH₃)₃"
BUTANE = Newman([ME, "H", "H"], [ME, "H", "H"])
METHYLBUTANE = Newman([ME, "H", ME], [ME, "H", "H"])


def kj(right, *numbers, **why):
    """Energies as choices. n14="..." is the reason why 14 kJ/mol is wrong."""
    return [(f"{n} kJ/mol", None if n == right else why["n" + str(n).replace(".", "_")]) for n in numbers]


ALKANES = [
    # Concepts: structure and names
    dict(chapter="alkanes", kind="concept", id="carbon-types", title="Primary, secondary, tertiary", parts=[
        dict(ask="Tap every primary carbon.", tap="[CH3:1]C([CH3:1])C[CH3:1]", every="primary",
             because="A primary carbon is joined to one other carbon. In a line drawing, that is every end of a line."),
        dict(ask="Tap every tertiary carbon.", tap="C[CH:1](C)[CH:1]1CC[CH:1](C)CC1", every="tertiary",
             because="A tertiary carbon is joined to three other carbons, so three lines meet there."),
        dict(ask="Tap every quaternary carbon.", tap="C[C:1](C)(C)C[C:1]1(C)CCCCC1", every="quaternary",
             because="Four lines meet at a quaternary carbon, so it has no hydrogens. You will use these names all the time, "
                     "because they decide how fast a carbon reacts and how stable its radical or carbocation is."),
    ]),
    dict(chapter="alkanes", kind="concept", id="alkane-isomers", title="Counting isomers", parts=[
        dict(ask="How many alkanes have the formula C₅H₁₂?", fact=("alkane isomers", 5), fixed=True,
             choices=count(3, 2, 5, n2="One is missing. Start from the straight chain, then move one carbon, then two.",
                           n4="Two of yours are the same molecule drawn differently. Try naming each one.",
                           n5="Some of yours are the same molecule drawn differently. Try naming each one."),
             because="They are pentane, 2-methylbutane and 2,2-dimethylpropane."),
        dict(ask="How many alkanes have the formula C₆H₁₄?", fact=("alkane isomers", 6), fixed=True,
             choices=count(5, 4, 7, n4="One is missing. Two of them have a four-carbon chain with two methyl groups.",
                           n6="Two of yours are the same molecule drawn differently. Try naming each one.",
                           n7="Some of yours are the same molecule drawn differently. Try naming each one."),
             because="They are hexane, 2-methylpentane, 3-methylpentane, 2,2-dimethylbutane and 2,3-dimethylbutane."),
        dict(ask="Which of these is the same molecule as the one at the top?", show=["CCCC(C)CC"], drawn=True, fact=("same molecule",),
             choices=[(Drawn("CCCC(C)CC", turn=90, bend=(1, 2, 3, 5)), None),
                      ("CCCCC(C)C", "The branch is on the second carbon here. It should be on the third."),
                      ("CCC(CC)CC", "The longest chain here has five carbons. It should have six."),
                      ("CCC(C)C(C)C", "This has two branches. It should have one.")],
             because="Both have six carbons in the longest chain and a methyl on the third. Bends in the drawing don’t matter, "
                     "because single bonds turn freely."),
    ]),
    dict(chapter="alkanes", kind="concept", id="alkane-names", title="Pick the right name", parts=[
        dict(ask="What is this molecule called?", show=[Drawn("CCCC(C)CC", turn=30, bend=(1, 2, 3, 5))], fact=("name",),
             choices=[("3-methylhexane", None), ("2-ethylpentane", "The longest chain has six carbons. It doesn’t have to be drawn in a straight line."),
                      ("4-methylhexane", "Number from the other end, so that the methyl gets a lower number."),
                      ("2-propylbutane", "The longest chain has six carbons. It doesn’t have to be drawn in a straight line.")],
             because="First find the longest chain, however it bends. Then number it from the end nearer the branch."),
        dict(ask="What is this molecule called?", show=["CC(C)CC(C)(C)C"], fact=("name",),
             choices=[("2,2,4-trimethylpentane", None), ("2,4,4-trimethylpentane", "Number from the other end. At the first difference, 2 is lower than 4."),
                      ("2,4-dimethylpentane", "There are three methyl groups, and each one needs a number."),
                      ("1,1,1,3-tetramethylbutane", "The longest chain has five carbons, and carbon 1 is always its end.")],
             because="Every branch needs its own number, even when two are on the same carbon. Choose the numbers that are lower at the first difference."),
        dict(ask="What is this molecule called?", show=["CCC(CC)CC(C)C"], fact=("name",),
             choices=[("4-ethyl-2-methylhexane", None), ("3-ethyl-5-methylhexane", "Number from the other end: 2,4 is lower than 3,5."),
                      ("2-methyl-4-ethylhexane", "The numbers are right, but branches are listed in alphabetical order."),
                      ("3-isobutylpentane", "The longest chain has six carbons.")],
             because="The numbers come first: 2,4 beats 3,5. Then list the branches alphabetically, so ethyl goes before methyl."),
        dict(ask="What is this molecule called?", show=["CCC1CCCC(C)C1"], fact=("name",),
             choices=[("1-ethyl-3-methylcyclohexane", None), ("1-methyl-3-ethylcyclohexane", "Branches are listed in alphabetical order."),
                      ("1-ethyl-5-methylcyclohexane", "Go around the ring the other way, which gives 1,3."),
                      ("3-ethyl-1-methylcyclohexane", "Both ways give 1 and 3. In a tie, the group that comes first alphabetically gets the lower number.")],
             because="On a ring, start at a branch and go the way that gives the lowest numbers. In a tie, the first group in the alphabet gets number 1."),
    ]),
    dict(chapter="alkanes", kind="concept", id="butyl-groups", title="The four butyl groups", parts=[
        dict(ask="Which one is sec-butyl bromide?", drawn=True, fact=("molecule called", "sec-butyl bromide"),
             choices=[("CCC(C)Br", None), ("CC(C)CBr", "This is isobutyl bromide. The bromine is on a primary carbon."),
                      ("CC(C)(C)Br", "This is tert-butyl bromide. The bromine is on a tertiary carbon."), ("CCCCBr", "This is butyl bromide. The bromine is on a primary carbon.")],
             because="sec means secondary: the carbon that holds the bromine is joined to two other carbons."),
        dict(ask="Which one is isobutyl bromide?", drawn=True, fact=("molecule called", "isobutyl bromide"),
             choices=[("CC(C)CBr", None), ("CCC(C)Br", "This is sec-butyl bromide. The bromine is on a secondary carbon."),
                      ("CC(C)(C)Br", "This is tert-butyl bromide. The bromine is on a tertiary carbon."), ("CC(C)Br", "This is isopropyl bromide. It has only three carbons.")],
             because="iso means a fork of two CH₃ groups at the far end of the chain. The bromine is on a CH₂."),
        dict(ask="Which one is tert-butyl bromide?", drawn=True, fact=("molecule called", "tert-butyl bromide"),
             choices=[("CC(C)(C)Br", None), ("CC(C)CBr", "This is isobutyl bromide. The bromine is on a primary carbon."),
                      ("CCC(C)Br", "This is sec-butyl bromide. The bromine is on a secondary carbon."), ("CCC(C)(C)Br", "This one has five carbons, and butyl means four.")],
             because="tert means tertiary: the carbon that holds the bromine is joined to three other carbons. These names have to be memorized."),
    ]),
    dict(chapter="alkanes", kind="concept", id="alkane-boiling", title="Alkanes and boiling points", parts=[
        dict(ask="Which one boils at the highest temperature?", drawn=True, fact=("boils highest",),
             choices=[("CCCCCCC", None), ("CCCCCC", "It boils at 69 °C. One of these has a longer chain."),
                      ("CCC(C)CC", "It boils at 63 °C. One of these has more carbons and no branch."), ("CCC(C)(C)C", "It boils at 50 °C. It has two branches, so its molecules touch less.")],
             because="Heptane boils at 98 °C. Alkanes only hold together by London dispersion forces, which grow with the size of the molecule."),
        dict(ask="These all have six carbons. Which one boils at the lowest temperature?", drawn=True, fact=("boils lowest",),
             choices=[("CCC(C)(C)C", None), ("CCCCCC", "It boils at 69 °C. A straight chain touches its neighbors along its whole length."),
                      ("CCC(C)CC", "It boils at 63 °C. One of these is more branched."), ("CC(C)C(C)C", "It boils at 58 °C. It is close, but one of these is rounder.")],
             because="2,2-dimethylbutane boils at 50 °C. The more branched a molecule is, the closer it is to a ball, and balls touch each other less."),
    ]),

    # Concepts: Newman projections
    dict(chapter="alkanes", kind="concept", id="read-newman", title="Read a Newman projection", parts=[
        dict(ask="Which molecule is this?", show=[Newman(["H", ME, ME], ["H", ME, "H"])], drawn=True, fact=("same molecule",),
             choices=[("CC(C)CC", None), ("CCCC", "The front carbon carries two CH₃ groups. This molecule has nowhere to look from that gives that."),
                      ("CC(C)C(C)C", "The back carbon carries only one CH₃, not two."), ("CCC(C)(C)C", "Neither carbon carries three CH₃ groups.")],
             because="The dot in the middle is the front carbon, and the circle is the back carbon. The front one has two CH₃ groups and an H, "
                     "and the back one has one CH₃. Together that is 2-methylbutane."),
        dict(ask="You look along the bond in the middle. Which picture do you see?", show=["CC(C)C(C)C"], drawn=True, fact=("same molecule",),
             choices=[(Newman(["H", ME, ME], ["H", ME, ME], 180), None),
                      (Newman([ME, "H", "H"], [ME, "H", "H"], 180), "That is butane. Each carbon in the middle should carry two CH₃ groups."),
                      (Newman([ME, ME, ME], ["H", ME, "H"]), "All three CH₃ groups are on one carbon here. They should be shared, two and two."),
                      (Newman(["H", ME, ME], [ME, "H", "H"], 180), "The back carbon is missing a CH₃.")],
             because="Each carbon in the middle carries two CH₃ groups and one H."),
    ]),
    dict(chapter="alkanes", kind="concept", id="turn-butane", title="Turn butane", parts=[
        dict(ask="You are looking along the middle bond of butane. Turn it until it has the least strain.", turn=BUTANE, start=0, every="lowest", right=[180],
             because="This is anti: the bonds are staggered, and the CH₃ groups are as far apart as they can be."),
        dict(ask="Now turn it until it has the most strain.", turn=BUTANE, start=180, every="highest", right=[0],
             because="This is fully eclipsed. The two CH₃ groups are lined up with each other, which costs about 19 kJ/mol compared with anti."),
        dict(ask="Now make a gauche conformation.", turn=BUTANE, start=0, every="gauche", right=[60, 300],
             because="Gauche means staggered, with the two CH₃ groups 60° apart. It costs about 3.8 kJ/mol compared with anti, because the groups bump a little."),
    ]),
    dict(chapter="alkanes", kind="concept", id="turn-methylbutane", title="Turn 2-methylbutane", parts=[
        dict(ask="You are looking along the bond between carbons 2 and 3. Turn it until it has the least strain.", turn=METHYLBUTANE, start=300, every="lowest", right=[60, 180],
             because="It is staggered, and the CH₃ on the back carbon is next to only one of the two in front. No position avoids both."),
        dict(ask="Now turn it until it has the most strain.", turn=METHYLBUTANE, start=60, every="highest", right=[0, 240],
             because="The bonds are eclipsed, and two of the CH₃ groups are lined up with each other."),
    ]),
    dict(chapter="alkanes", kind="concept", id="add-up-strain", title="Add up the strain", parts=[
        dict(ask="When two C–H bonds are lined up, it costs about 4 kJ/mol. How much strain does eclipsed ethane have?", show=[Newman(["H"] * 3, ["H"] * 3, 0)], fixed=True,
             fact=("barrier", Newman(["H"] * 3, ["H"] * 3, 0), Newman(["H"] * 3, ["H"] * 3)),
             choices=kj(12, 4, 8, 12, 24, n4="That is for one pair. Count how many pairs are lined up.", n8="Count again. Every front bond has a partner behind it.",
                        n24="There are six hydrogens, but they make three pairs."),
             because="Three pairs of bonds are lined up: 3 × 4 = 12. This is the energy it takes to turn ethane’s bond."),
        dict(ask="A CH₃ lined up with an H costs about 6 kJ/mol. How much strain does eclipsed propane have?", show=[Newman([ME, "H", "H"], ["H"] * 3, 0)], fixed=True,
             fact=("barrier", Newman([ME, "H", "H"], ["H"] * 3, 0), Newman([ME, "H", "H"], ["H"] * 3)),
             choices=kj(14, 6, 12, 14, 18, n6="That is only the CH₃ pair. Two pairs of hydrogens are lined up too.", n12="That is ethane. One of the pairs here has a CH₃.",
                        n18="Only one of the three pairs has a CH₃."),
             because="One pair has a CH₃ and two pairs are only hydrogens: 6 + 4 + 4 = 14."),
        dict(ask="Two CH₃ groups lined up cost about 11 kJ/mol. How much strain does this have?", show=[Newman([ME, "H", "H"], [ME, "H", "H"], 0)], fixed=True,
             fact=("barrier", BUTANE.turned(0), BUTANE.turned(180)),
             choices=kj(19, 11, 14, 16, 19, n11="That is only the CH₃ pair. Two pairs of hydrogens are lined up too.", n14="That is eclipsed propane. Here both carbons carry a CH₃.",
                        n16="That would be right if each CH₃ were lined up with an H. Here they are lined up with each other."),
             because="11 + 4 + 4 = 19. That is why butane spends almost no time in this position."),
    ]),

    # Concepts: rings and chairs
    dict(chapter="alkanes", kind="concept", id="ring-strain", title="Strained rings", parts=[
        dict(ask="Which ring has the most strain?", drawn=True, fact=("most ring strain",),
             choices=[("C1CC1", None), ("C1CCC1", "It is strained too, but its angles are closer to 109.5° than those of one other ring."),
                      ("C1CCCC1", "Its angles are close to 109.5°, so it has only a little strain."), ("C1CCCCC1", "It folds into a shape with almost no strain.")],
             because="Cyclopropane has about 115 kJ/mol of strain, just ahead of cyclobutane with about 110."),
        dict(ask="Where does the strain in cyclopropane come from?",
             choices=[("Its 60° angles, and C–H bonds that are all eclipsed", None), ("Its CH₂ groups, which bump into each other across the ring", "The ring is so small that nothing is across from anything."),
                      ("Its hydrogens, which are axial", "Only chairs have axial bonds. Three carbons always lie flat."), ("Its carbons, which are sp²", "Every carbon makes four single bonds, so none of them is sp².")],
             because="Carbon prefers 109.5°, and three carbons can only make a triangle. The triangle is flat, so every C–H bond is lined up with its neighbors too."),
        dict(ask="Which ring has the least strain?", drawn=True, fact=("least ring strain",),
             choices=[("C1CCCCC1", None), ("C1CCC1", "Its angles are squeezed to about 90°."), ("C1CCCC1", "It has a little strain, because some of its C–H bonds are nearly eclipsed."),
                      ("C1CCCCCC1", "It has a little strain, because its bonds can’t all be staggered.")],
             because="Cyclohexane isn’t flat. It folds into a chair, where the angles are close to 109.5° and every bond is staggered."),
    ]),
    dict(chapter="alkanes", kind="concept", id="find-axial", title="Axial and equatorial", parts=[
        dict(ask="Tap all six equatorial bonds.", tap=Chair(every=True), every="equatorial", right=[(1, "down"), (2, "up"), (3, "down"), (4, "up"), (5, "down"), (6, "up")],
             because="Equatorial bonds point out to the side, around the ring’s equator. Each carbon has one."),
        dict(ask="Tap every axial bond that points up.", tap=Chair(every=True), every="axial up", right=[(1, "up"), (3, "up"), (5, "up")],
             because="Axial bonds go straight up and straight down, and they take turns around the ring. Three point up and three point down."),
        dict(ask="Tap every equatorial bond that points up.", tap=Chair(flipped=True, every=True), every="equatorial up", right=[(1, "up"), (3, "up"), (5, "up")],
             because="Each carbon has one bond that points up and one that points down. Where the axial bond points down, the equatorial one points slightly up."),
    ]),
    dict(chapter="alkanes", kind="concept", id="place-on-chair", title="Put a group on a chair", parts=[
        dict(ask="The CH₃ is in place. Tap where Cl goes to make trans-1-chloro-4-methylcyclohexane.", tap=Chair({1: (ME, "up")}, every=True), one=True,
             every=("Cl", "trans-1-chloro-4-methylcyclohexane"), right=[(4, "down")],
             because="Trans means that one group points up and the other points down. On carbons 1 and 4, that makes both axial or both equatorial."),
        dict(ask="Tap where Cl goes to make cis-1-chloro-3-methylcyclohexane.", tap=Chair({5: (ME, "down")}, every=True), one=True,
             every=("Cl", "cis-1-chloro-3-methylcyclohexane"), right=[(1, "down"), (3, "down")],
             because="Cis means that both point the same way. On carbons 1 and 3, that makes both axial or both equatorial."),
        dict(ask="Tap where Cl goes to make trans-1-chloro-2-methylcyclohexane.", tap=Chair({2: (ME, "up")}, every=True), one=True,
             every=("Cl", "trans-1-chloro-2-methylcyclohexane"), right=[(1, "down"), (3, "down")],
             because="They are on neighboring carbons, and one points up while the other points down. Here both are equatorial."),
    ]),
    dict(chapter="alkanes", kind="concept", id="which-chair", title="From flat to chair", parts=[
        dict(ask="Which chair is this molecule?", show=["C[C@@H]1CCCC[C@@H]1C"], drawn=True, fact=("same molecule",),
             choices=[(Chair({3: (ME, "up"), 4: (ME, "up")}), None),
                      (Chair({3: (ME, "down"), 4: (ME, "up")}), "One CH₃ points up and the other points down, so this is the trans isomer."),
                      (Chair({3: (ME, "down"), 5: (ME, "down")}), "The CH₃ groups should be on neighboring carbons.")],
             because="Both groups are on wedges or both on dashes, so they are cis. On a chair they both point up or both point down. "
                     "On neighboring carbons, that makes one axial and one equatorial."),
        dict(ask="Which chair is this molecule?", show=["C[C@H]1CC[C@H](C)CC1"], drawn=True, fact=("same molecule",),
             choices=[(Chair({1: (ME, "down"), 4: (ME, "up")}), None),
                      (Chair({1: (ME, "up"), 4: (ME, "up")}), "Both CH₃ groups point up, so this is the cis isomer."),
                      (Chair({1: (ME, "down"), 3: (ME, "up")}), "Count around the ring. The CH₃ groups should be on carbons 1 and 4.")],
             because="One wedge and one dash means trans, so one CH₃ points up and the other points down."),
    ]),
    dict(chapter="alkanes", kind="concept", id="ring-flip", title="Flip the ring", parts=[
        dict(ask="What does this chair look like after a ring flip?", show=[Chair({1: (ME, "up")})], drawn=True, fact=("after a flip",),
             choices=[(Chair({1: (ME, "up")}, True), None), (Chair({1: (ME, "down")}, True), "The CH₃ is still axial here. A flip turns every axial bond into an equatorial one.")],
             because="Every axial group becomes equatorial, and every equatorial group becomes axial."),
        dict(ask="What does this chair look like after a ring flip?", show=[Chair({2: (ME, "down"), 1: ("Cl", "down")})], drawn=True, fact=("after a flip",),
             choices=[(Chair({2: (ME, "down"), 1: ("Cl", "down")}, True), None),
                      (Chair({2: (ME, "down"), 1: ("Cl", "up")}, True), "The Cl pointed down before the flip, so it must still point down. This is a different molecule."),
                      (Chair({2: (ME, "up"), 1: ("Cl", "down")}, True), "The CH₃ pointed down before the flip, so it must still point down. This is a different molecule.")],
             because="A flip swaps axial and equatorial, but a group that points down still points down. No bond breaks, so cis stays cis."),
    ]),
    dict(chapter="alkanes", kind="concept", id="flip-cost", title="What a flip costs", parts=[
        dict(ask="An axial CH₃ costs about 7.6 kJ/mol. How much less stable is this molecule after a ring flip?", show=[Chair({1: (ME, "down"), 4: (ME, "up")})], fixed=True,
             fact=("cost of flipping", Chair({1: (ME, "down"), 4: (ME, "up")})),
             choices=kj(15.2, 0, 7.6, 15.2, n0="Both CH₃ groups are equatorial now. Think about where they go.", n7_6="That is for one axial CH₃. How many are there after the flip?"),
             because="Both CH₃ groups go from equatorial to axial: 2 × 7.6 = 15.2. So almost every molecule sits in the chair you see here."),
        dict(ask="And this one?", show=[Chair({1: (ME, "up"), 4: (ME, "up")})], fixed=True, fact=("cost of flipping", Chair({1: (ME, "up"), 4: (ME, "up")})),
             choices=kj(0, 0, 7.6, 15.2, n7_6="One CH₃ becomes axial, but what happens to the other one?", n15_2="One CH₃ is axial now. Count again after the flip."),
             because="One CH₃ goes from axial to equatorial, and the other goes the opposite way. Both chairs have one axial CH₃, so they are equally stable."),
    ]),
    dict(chapter="alkanes", kind="concept", id="best-chair", title="The most stable chair", parts=[
        dict(ask="These are the two chairs of trans-1,2-dimethylcyclohexane. Which one is more stable?", drawn=True, fact=("least strain",),
             choices=[(Chair({3: (ME, "down"), 4: (ME, "up")}), None), (Chair({3: (ME, "down"), 4: (ME, "up")}, True), "Both CH₃ groups are axial, so both bump into the axial hydrogens on their side.")],
             because="Groups have more room when they are equatorial. An axial group is close to the two other axial bonds on its side of the ring."),
        dict(ask="These are the two chairs of cis-1-tert-butyl-4-methylcyclohexane. Which one is more stable?", drawn=True, fact=("least strain",),
             choices=[(Chair({1: (ME, "up"), 4: (TBU, "up")}), None), (Chair({1: (TBU, "up"), 4: (ME, "up")}), "The bigger group is axial here, and it needs the room more.")],
             because="They can’t both be equatorial, so the bigger group wins. A tert-butyl group is so large that it is almost never axial."),
        dict(ask="These are the two chairs of one molecule. Which one is more stable?", drawn=True, fact=("least strain",),
             choices=[(Chair({3: (ME, "down"), 4: (ME, "up"), 6: (ME, "down")}), None), (Chair({3: (ME, "down"), 4: (ME, "up"), 6: (ME, "down")}, True), "Two CH₃ groups are axial here. The other chair has only one.")],
             because="Count the axial groups. This chair has one, and the other has two."),
    ]),
    dict(chapter="alkanes", kind="concept", id="stable-isomer", title="Cis or trans?", parts=[
        dict(ask="Which isomer is more stable?", drawn=True, fact=("most stable isomer",), labels={"C[C@@H]1CCCC[C@H]1C": "trans", "C[C@@H]1CCCC[C@@H]1C": "cis"},
             choices=[("C[C@@H]1CCCC[C@H]1C", None), ("C[C@@H]1CCCC[C@@H]1C", "This is cis. On neighboring carbons, one of two cis groups is always axial.")],
             because="In the trans isomer, both CH₃ groups can be equatorial at the same time."),
        dict(ask="And now?", drawn=True, fact=("most stable isomer",), labels={"C[C@@H]1CCC[C@H](C)C1": "cis", "C[C@H]1CCC[C@H](C)C1": "trans"},
             choices=[("C[C@@H]1CCC[C@H](C)C1", None), ("C[C@H]1CCC[C@H](C)C1", "This is trans. On carbons 1 and 3, one of two trans groups is always axial.")],
             because="On carbons 1 and 3 it is the other way around: the cis isomer can have both CH₃ groups equatorial. "
                     "There is no need to memorize this. Draw the chair, and see which isomer can put both groups in equatorial places."),
    ]),

    # Reagents
    dict(chapter="alkanes", kind="reagent", id="make-an-alkane", title="Three ways to an alkane", parts=[
        dict(ask="Which reagent does this?", show=["C=C1CCCCC1"], over="?", to="CC1CCCCC1", rule="hydrogenate",
             choices=[("H₂, Pd/C", None), ("NaBH₄", "This reduces C=O bonds, not C=C bonds."), ("HBr", "This adds H and Br, not two hydrogens."), ("H₂O, H₂SO₄", "This adds H and OH, not two hydrogens.")],
             because="Hydrogen adds across the double bond on the surface of the palladium."),
        dict(ask="Which reagents do this?", show=["BrC1CCCCC1"], over="?", to="C1CCCCC1", rule="bromide to alkane",
             choices=[("1. Mg, ether  2. H₂O", None), ("NaOEt, heat", "This takes away HBr and leaves an alkene."), ("NaOH, H₂O", "This gives an alkene or an alcohol, not an alkane."), ("H₂O", "Nothing here puts a hydrogen on the carbon that holds bromine.")],
             because="Magnesium makes a Grignard reagent, whose carbon is a strong base. It takes a hydrogen from water."),
        dict(ask="Which reagents do this?", show=["O=C1CCCCC1"], over="?", to="C1CCCCC1", rule="remove C=O",
             choices=[("NH₂NH₂, KOH, heat", None), ("NaBH₄", "This stops at the alcohol."), ("LiAlH₄, then H₂O", "This stops at the alcohol."), ("PCC", "This oxidizes alcohols. It does nothing to a ketone.")],
             because="This is the Wolff–Kishner reduction. It turns a C=O into a CH₂, and the oxygen leaves as water."),
    ]),

    # Products
    dict(chapter="alkanes", kind="product", id="pick-a-hydrogen", title="Bromine picks a hydrogen", parts=[dict(
        ask="What is the main product?", show=["CC1CCCCC1"], over="Br₂, light", to="?", drawn=True, rule="tertiary bromide",
        choices=[("CC1(Br)CCCCC1", None), ("BrCC1CCCCC1", "The radical would be primary. One of these comes from a more stable radical."),
                 ("CC1CCCCC1Br", "The radical would be secondary. One of these comes from a more stable radical."), ("CC1(O)CCCCC1", "There is no oxygen here to make an alcohol.")],
        because="Light splits Br₂ into two bromine atoms, and a bromine atom takes the hydrogen that leaves the most stable radical. That is the tertiary one.")]),
    dict(chapter="alkanes", kind="product", id="count-chlorides", title="How many products?", parts=[
        dict(ask="One Cl replaces one H. How many different products can form, not counting stereoisomers?", show=["CCC(C)C"], over="Cl₂, light", to="?", fixed=True, fact=("different hydrogens", "CCC(C)C"),
             choices=count(4, 2, 5, n2="Check each carbon in turn. More than two give a different product.", n3="One is missing. The CH₃ at one end isn’t the same as the two at the other end.",
                           n5="The two CH₃ groups on the same carbon give the same product."),
             because="There are five carbons, but the two CH₃ groups of the fork are equivalent. That leaves four different places. Chlorine isn’t very picky, so you get all four."),
        dict(ask="And from this one?", show=["CC(C)(C)C"], over="Cl₂, light", to="?", fixed=True, fact=("different hydrogens", "CC(C)(C)C"),
             choices=count(1, 1, 4, n2="The carbon in the middle has no hydrogens.", n3="All four CH₃ groups are equivalent.", n4="All four CH₃ groups are equivalent."),
             because="All twelve hydrogens are equivalent, so there is only one product. This is why the reaction works well for this molecule."),
        dict(ask="And from this one?", show=["CC1CCCCC1"], over="Cl₂, light", to="?", fixed=True, fact=("different hydrogens", "CC1CCCCC1"),
             choices=count(5, 3, 7, n3="Count the CH₃, the carbon that holds it, and then the different places around the ring.", n4="One is missing. Count around the ring until you are opposite the CH₃.",
                           n6="The two halves of the ring are mirror images, so they give the same products.", n7="The two halves of the ring are mirror images, so they give the same products."),
             because="They are the CH₃, the carbon that holds it, and carbons 2, 3 and 4 of the ring. Carbons 5 and 6 match carbons 3 and 2."),
    ]),
    dict(chapter="alkanes", kind="product", id="burn-it", title="Burn it completely", parts=[
        dict(ask="How many O₂ does it take to burn one propane, C₃H₈, to CO₂ and water?", fact=("oxygen to burn", "CCC"), fixed=True,
             choices=count(5, 3, 7, n3="That is enough for the three CO₂, but the hydrogens need oxygen too.", n4="Three CO₂ and four H₂O hold ten oxygen atoms.",
                           n6="Three CO₂ and four H₂O hold ten oxygen atoms.", n7="You may have counted one O₂ for each molecule of product. H₂O needs only half an O₂."),
             because="You make 3 CO₂ and 4 H₂O. They hold 6 + 4 = 10 oxygen atoms, which is 5 O₂."),
        dict(ask="And to burn one cyclohexane, C₆H₁₂?", show=["C1CCCCC1"], fact=("oxygen to burn", "C1CCCCC1"), fixed=True,
             choices=[("6", "That is enough for the six CO₂, but the hydrogens need oxygen too."), ("9", None), ("12", "You may have counted one O₂ for each molecule of product. H₂O needs only half an O₂."),
                      ("18", "That is the number of oxygen atoms. Each O₂ has two.")],
             because="You make 6 CO₂ and 6 H₂O. They hold 12 + 6 = 18 oxygen atoms, which is 9 O₂."),
    ]),

    # Synthesis
    dict(chapter="alkanes", kind="synthesis", id="wake-an-alkane", title="Make an alkane useful", parts=[
        dict(ask="An alkane has no functional group to work with. This takes two steps. What goes first?", show=["CC1CCCCC1"], over="1. ?  2. ?", to="CC1=CCCCC1", rule="tertiary bromide", answer="CC1(Br)CCCCC1",
             choices=[("Br₂, light", None), ("Br₂ in the dark", "Without light, Br₂ doesn’t react with an alkane."), ("HBr", "An alkane has no double bond or OH for HBr to react with."), ("NaOEt, heat", "There is no leaving group yet, so a base has nothing to do.")],
             because="Radical bromination is one of the few reactions an alkane has. It puts a leaving group on the tertiary carbon."),
        dict(ask="Now you have a tertiary bromide. What goes second?", show=["CC1(Br)CCCCC1"], over="?", to="CC1=CCCCC1", rule="e2",
             choices=[("NaOEt, EtOH, heat", None), ("H₂, Pd/C", "This adds hydrogen. You need to take some away."), ("Mg, ether, then H₂O", "This would take you back to the alkane."), ("Br₂, light", "You already have the leaving group you need.")],
             because="A small, strong base takes HBr away by E2, and the more substituted alkene is the main product. An alkene can be turned into almost anything else."),
    ]),
    dict(chapter="alkanes", kind="synthesis", id="remove-oh", title="Take an OH away", parts=[
        dict(ask="This takes two steps. What goes first?", show=["CC1(O)CCCCC1"], over="1. ?  2. ?", to="CC1CCCCC1", rule="dehydrate", answer="CC1=CCCCC1",
             choices=[("H₂SO₄, heat", None), ("H₂, Pd/C", "Hydrogen adds to a double bond, and there isn’t one yet."), ("NaOH", "OH⁻ is a poor leaving group, so a base can’t push it out."), ("PCC", "A tertiary alcohol has no hydrogen on its carbon to lose, so it doesn’t oxidize.")],
             because="Acid turns OH into water, which leaves. Losing a hydrogen next door gives the alkene."),
        dict(ask="Now you have an alkene. What goes second?", show=["CC1=CCCCC1"], over="?", to="CC1CCCCC1", rule="hydrogenate",
             choices=[("H₂, Pd/C", None), ("NaBH₄", "This reduces C=O bonds, not C=C bonds."), ("H₂O, H₂SO₄", "This would put the OH back."), ("HBr", "This would add a bromine.")],
             because="Both new hydrogens add across the double bond, and an alkane is left."),
    ]),
]
