"""Every multiple-choice problem on the site, in the order it appears within its chapter.

Each problem is a dict:
  chapter, id, title
  kind      "concept", "reagent", "product" or "synthesis".
  parts     one or more questions, answered in turn.

Each part is a dict:
  ask       the question.
  show      optional SMILES to draw, starting material first.
  over      optional reagents to write over a reaction arrow.
  to        optional SMILES of the product to draw after the arrow. "?" draws a question mark.
  choices   [(choice, why it is wrong), ...]. The right choice has None instead of a reason.
  drawn     True if the choices are SMILES to draw. Otherwise they are words.
  fixed     True to keep the choices in this order. Otherwise they are shuffled.
  because   shown once the right choice is picked.
  proof     optional (reactants, [steps of arrows]). visualchem works it out, and the export stops
            unless the right answer (or ``to``, if the choices are words) is among the products.
  labels    optional {SMILES: "R", "S", "E", "Z", "cis" or "trans"} for each such word in the text.
            If a molecule has several stereocenters, "R" says that all of them are R.
  rule      optional name of a rule in rules.py that must turn the first of ``show`` into the answer.
  answer    optional SMILES the proof must make, if it is neither the right choice nor ``to``.
"""

S_BROMIDE, R_BROMIDE = "CC[C@H](C)Br", "CC[C@@H](C)Br"
S_AZIDE, R_AZIDE = "CC[C@H](C)N=[N+]=[N-]", "CC[C@@H](C)N=[N+]=[N-]"
S_THIOL, R_THIOL = "CC[C@H](C)S", "CC[C@@H](C)S"
S_TOSYLATE = "CC[C@H](C)OS(=O)(=O)c1ccc(C)cc1"
WAYS = ["SN1", "SN2", "E1", "E2"]


def way(right, **wrong):
    """The four mechanisms as choices, with a reason for each wrong one."""
    return [(w, None if w == right else wrong[w]) for w in WAYS]


QUESTIONS = [
    # Substitution: concepts
    dict(chapter="substitution", kind="concept", id="sn2-rate", title="Fastest in SN2", parts=[dict(
        ask="Which of these reacts fastest with NaCN in DMSO?",
        choices=[("CBr", None),
                 ("CCBr", "It reacts quickly, but its extra carbon gets in the way a little. One of these is less crowded."),
                 ("CC(C)Br", "Two carbon groups crowd the back of this carbon, so attack is much slower."),
                 ("CC(C)(C)Br", "Three carbon groups block the back of this carbon, so SN2 doesn’t happen here.")],
        drawn=True,
        because="SN2 needs a clear path to the back of the carbon. Methyl is the least crowded, then primary, then "
                "secondary. Tertiary doesn’t react this way.")]),
    dict(chapter="substitution", kind="concept", id="sn1-rate", title="Fastest in SN1", parts=[dict(
        ask="Which of these reacts fastest in warm methanol by SN1?",
        choices=[("CC(C)(C)Br", None),
                 ("CC(C)Br", "It would form a secondary carbocation. One of these forms a more stable one."),
                 ("CCCBr", "Bromide would have to leave a primary carbocation, which is too unstable to form."),
                 ("CBr", "A methyl carbocation is the least stable of all, so SN1 doesn’t happen here.")],
        drawn=True,
        because="The slow step of SN1 is making the carbocation. Tertiary carbocations are the most stable of these, so "
                "they form fastest. This is the opposite order from SN2.")]),
    dict(chapter="substitution", kind="concept", id="leaving-group", title="Leaving groups", parts=[
        dict(ask="Which halide is the best leaving group?", fixed=True,
             choices=[("Fluoride, F⁻", "Fluoride is the strongest base of the four, and it holds on to carbon tightly."),
                      ("Chloride, Cl⁻", "Chloride is a fair leaving group, but two of the others are better."),
                      ("Bromide, Br⁻", "Bromide is a good leaving group, but one of the others is better."),
                      ("Iodide, I⁻", None)],
             because="Good leaving groups are weak bases. HI is the strongest acid of the four, so I⁻ is the weakest base."),
        dict(ask="Which of these has a leaving group that is ready to go, without adding acid?", drawn=True,
             choices=[("CCCOS(C)(=O)=O", None),
                      ("CCCO", "Hydroxide is a strong base, so OH doesn’t leave by itself. It needs acid or another change first."),
                      ("CCCOC", "Methoxide is a strong base, so it doesn’t leave from an ordinary ether."),
                      ("CCCN", "NH₂⁻ is an even stronger base than hydroxide, so it doesn’t leave.")],
             because="This is a mesylate. Its leaving group spreads its charge over three oxygens, so it is a very weak base. "
                     "Tosylates work the same way."),
    ]),
    dict(chapter="substitution", kind="concept", id="rate-laws", title="Rate laws", parts=[
        dict(ask="In an SN2 reaction, you double the amount of alkyl halide and the amount of nucleophile. What happens to the rate?",
             fixed=True,
             choices=[("It stays the same", "Both of them take part in the one step, so both change the rate."),
                      ("It doubles", "That would be right if you doubled only one of them."),
                      ("It goes up four times", None),
                      ("It goes up eight times", "Each one doubles the rate once: 2 × 2.")],
             because="Rate = k[alkyl halide][nucleophile]. Doubling each one doubles the rate twice, and 2 × 2 = 4."),
        dict(ask="In an SN1 reaction, you double only the amount of nucleophile. What happens to the rate?", fixed=True,
             choices=[("It stays the same", None),
                      ("It halves", "Adding nucleophile doesn’t slow the reaction down."),
                      ("It doubles", "That would be SN2. In SN1, the nucleophile arrives after the slow step."),
                      ("It goes up four times", "The nucleophile isn’t in the rate law at all.")],
             because="Rate = k[alkyl halide]. The slow step is the leaving group leaving, and the nucleophile isn’t part of it."),
    ]),
    dict(chapter="substitution", kind="concept", id="solvents", title="Choosing a solvent", parts=[
        dict(ask="Which solvent makes NaCN react fastest with 1-bromobutane?",
             choices=[("DMSO", None),
                      ("Methanol", "Its O–H groups surround cyanide with hydrogen bonds, which slows the attack."),
                      ("Water", "Its O–H groups surround cyanide with hydrogen bonds, and 1-bromobutane hardly dissolves in it."),
                      ("Hexane", "NaCN is a salt, and it doesn’t dissolve in hexane.")],
             because="DMSO is polar enough to dissolve the salt, but it has no O–H or N–H to hydrogen-bond to cyanide. That "
                     "leaves the nucleophile free to attack. Solvents like this are called polar aprotic."),
        dict(ask="Why does a polar protic solvent such as methanol help SN1?",
             choices=[("It stabilizes the ions that form in the slow step", None),
                      ("It makes the nucleophile stronger", "It makes the nucleophile weaker, by hydrogen-bonding to it. SN1 doesn’t depend on the nucleophile."),
                      ("It pushes the leaving group out from the back", "Nothing pushes the group out in SN1. It leaves on its own."),
                      ("It stops the carbocation from forming", "SN1 needs the carbocation, so that would slow it down.")],
             because="The slow step makes a carbocation and an anion. A polar protic solvent surrounds and stabilizes both."),
    ]),
    dict(chapter="substitution", kind="concept", id="sn-stereo", title="What happens to R and S", parts=[
        dict(ask="(R)-3-chloro-3-methylhexane reacts with methanol by SN1. What do you get?",
             show=["CCC[C@](C)(Cl)CC"], over="MeOH", to="?", labels={"CCC[C@](C)(Cl)CC": "R"},
             choices=[("A mixture of R and S", None),
                      ("Only R", "The carbocation is flat, so nothing holds methanol to one side."),
                      ("Only S", "That is what SN2 would do. Here the leaving group has gone before methanol attacks."),
                      ("A product with no stereocenter", "The carbon still has four different groups once methanol joins.")],
             because="Methanol can reach the flat carbocation from either side, so both form. In practice there is often a "
                     "little more of the inverted one, because the leaving group blocks its own side for a moment."),
        dict(ask="(R)-2-bromobutane reacts with NaSH by SN2. What do you get?",
             show=[R_BROMIDE], over="NaSH", to="?", labels={R_BROMIDE: "R", S_THIOL: "S"},
             choices=[("Only the S product", None),
                      ("Only the R product", "Keeping the arrangement would need attack from the front, where bromine is."),
                      ("A mixture of R and S", "That is what SN1 does. SN2 has no flat carbocation."),
                      ("A product with no stereocenter", "The carbon still has four different groups.")],
             because="SN2 always attacks from the back, so the carbon turns inside out. Here that changes R to S. The letter "
                     "doesn’t have to change every time, because it depends on the priorities of the groups."),
    ]),

    # Substitution: reagents
    dict(chapter="substitution", kind="reagent", id="make-nitrile", title="Make a nitrile", parts=[dict(
        ask="Which reagent does this?", show=["CCCCBr"], over="?", to="CCCCC#N",
        proof=(["[C-]#N", "CCCCBr"], [[("C1 lone pair", "C5"), ("C5-Br1 bond", "Br1")]]),
        choices=[("NaCN in DMSO", None),
                 ("NaOH in water", "Hydroxide would put an OH there and make butan-1-ol."),
                 ("KOtBu", "This bulky base would take a hydrogen instead and make but-1-ene."),
                 ("NaN₃ in DMF", "Azide would attack in the same way, but it would add three nitrogens and no carbon.")],
        because="Cyanide is a good nucleophile, and the carbon is primary, so SN2 is easy. It also adds one carbon to the chain.")]),
    dict(chapter="substitution", kind="reagent", id="make-thiol", title="Make a thiol", parts=[dict(
        ask="Which reagent does this as the main reaction?", show=[R_BROMIDE], over="?", to=S_THIOL, labels={R_BROMIDE: "R", S_THIOL: "S"},
        proof=(["[SH-]", R_BROMIDE], [[("S1 lone pair", "C3"), ("C3-Br1 bond", "Br1")]]),
        choices=[("NaSH", None),
                 ("H₂SO₄", "It contains sulfur, but it is a strong acid and not a sulfur nucleophile."),
                 ("NaOH, heat", "Hydroxide has no sulfur, and with a secondary halide and heat it mostly causes elimination."),
                 ("KOtBu", "This strong, bulky base would make alkenes.")],
        because="HS⁻ is a strong nucleophile but only a weak base, so it substitutes even at a secondary carbon. The "
                "arrangement flips from R to S, which tells you it was SN2.")]),
    dict(chapter="substitution", kind="reagent", id="make-tertiary-ether", title="Make a tertiary ether", parts=[dict(
        ask="Which reagent gives this ether as the main substitution product?", show=["CC(C)(C)Cl"], over="?", to="COC(C)(C)C",
        proof=(["CC(C)(C)Cl", "[H]OC", "CO"], [[("C2-Cl1 bond", "Cl1")], [("O1 lone pair", "C2")],
                                                [("O2 lone pair", "H1"), ("H1-O1 bond", "O1")]]),
        choices=[("Methanol", None),
                 ("NaOMe in methanol, heat", "Methoxide is a strong base. With a tertiary halide it causes E2 and makes an alkene."),
                 ("CH₃I", "Iodomethane has no oxygen to give, and it isn’t a nucleophile."),
                 ("NaOH in water", "Hydroxide has no methyl group, and as a strong base it mostly causes E2.")],
        because="A tertiary carbon is too crowded for SN2. Methanol is a weak base, so the chloride leaves first and methanol "
                "attacks the carbocation (SN1). A little alkene forms too, by E1.")]),

    # Substitution: products
    dict(chapter="substitution", kind="product", id="azide-product", title="Azide and a secondary bromide", parts=[dict(
        ask="What is the main product?", show=[S_BROMIDE], over="NaN₃, DMF", to="?", drawn=True,
        labels={S_BROMIDE: "S", R_AZIDE: "R"},
        proof=(["[N-]=[N+]=[N-]", S_BROMIDE], [[("N1 lone pair", "C3"), ("C3-Br1 bond", "Br1")]]),
        choices=[(R_AZIDE, None),
                 (S_AZIDE, "The group is right, but SN2 flips the arrangement. This one kept it."),
                 ("CCCCN=[N+]=[N-]", "The new group goes on the carbon that bromide left, which is not the end one."),
                 ("C/C=C/C", "Azide is a good nucleophile but a weak base, so it substitutes rather than eliminates.")],
        because="Azide is a strong nucleophile and a weak base, so this is SN2. Attack from the back turns S into R.")]),
    dict(chapter="substitution", kind="product", id="ring-product", title="Substitution on a ring", parts=[dict(
        ask="What is the main product?", show=["C[C@H]1CC[C@@H](Br)C1"], over="NaSMe, DMF", to="?", drawn=True,
        labels={"C[C@H]1CC[C@@H](Br)C1": "cis", "CS[C@H]1CC[C@H](C)C1": "trans"},
        proof=(["C[S-]", "C[C@H]1CC[C@@H](Br)C1"], [[("S1 lone pair", "C6"), ("C6-Br1 bond", "Br1")]]),
        choices=[("CS[C@H]1CC[C@H](C)C1", None),
                 ("CS[C@@H]1CC[C@H](C)C1", "This one is still cis. SN2 puts the new group on the opposite face from bromide."),
                 ("CC1CC=CC1", "MeS⁻ is a good nucleophile but a weak base, so elimination is only a side reaction."),
                 ("CSC1(C)CCCC1", "The new group goes on the carbon that bromide left, not on the one with the methyl.")],
        because="Backside attack moves the substituent to the other face, so cis becomes trans. The carbon with the methyl "
                "group takes no part, so it stays as it was.")]),
    dict(chapter="substitution", kind="product", id="shift-product", title="Watch the carbocation", parts=[dict(
        ask="What is the main substitution product?", show=["CC(C)C(C)Br"], over="MeOH, warm", to="?", drawn=True,
        proof=(["CC(Br)C([H])(C)C", "[H]OC", "CO"],
               [[("C2-Br1 bond", "Br1")], [("C3-H1 bond", "H1-C2")], [("O1 lone pair", "C3")],
                [("O2 lone pair", "H2"), ("H2-O1 bond", "O1")]]),
        choices=[("CCC(C)(C)OC", None),
                 ("COC(C)C(C)C", "This would be right without a rearrangement. The first carbocation is secondary, with a tertiary carbon next door."),
                 ("CC(C)CCOC", "This would need a primary carbocation, which is too unstable to form.")],
        because="Bromide leaves a secondary carbocation. A hydrogen moves over from next door with its electrons, which "
                "makes a tertiary one, and methanol attacks there.")]),
    dict(chapter="substitution", kind="product", id="thf-product", title="Both ends of one molecule", parts=[dict(
        ask="What is the main product, in dilute solution?", show=["OCCCCBr"], over="NaH", to="?", drawn=True,
        proof=(["[O-]CCCCBr"], [[("O1 lone pair", "C4"), ("C4-Br1 bond", "Br1")]]),
        choices=[("C1CCOC1", None),
                 ("OCCCCO", "NaH gives no hydroxide. It is a base that takes the hydrogen from the OH group."),
                 ("C=CCCO", "Elimination would give this, but closing a five-membered ring is faster."),
                 ("CCCCO", "NaH acts as a base here. It doesn’t swap bromine for hydrogen.")],
        because="NaH turns the OH into an alkoxide, which attacks the carbon at the other end of its own chain. Five-membered "
                "rings close quickly.")]),
    dict(chapter="substitution", kind="product", id="chemoselective", title="Two leaving groups", parts=[dict(
        ask="Only one equivalent of cyanide is added. What is the main product?", show=["ClCCCBr"], over="NaCN (1 equiv.)", to="?", drawn=True,
        proof=(["[C-]#N", "ClCCCBr"], [[("C1 lone pair", "C4"), ("C4-Br1 bond", "Br1")]]),
        choices=[("N#CCCCCl", None),
                 ("N#CCCCBr", "This lost chloride. Compare the two leaving groups."),
                 ("N#CCCCC#N", "This takes two equivalents of cyanide, and only one was added."),
                 ("C=CCCl", "Cyanide is a good nucleophile and both carbons are primary, so substitution wins.")],
        because="Both carbons are primary, so the better leaving group decides. Bromide leaves faster than chloride.")]),

    # Substitution: synthesis
    dict(chapter="substitution", kind="synthesis", id="alcohol-to-azide", title="From an alcohol to an azide", parts=[
        dict(ask="This takes two steps. What goes first?", show=["CC[C@H](C)O"], over="1. ?  2. ?", to=R_AZIDE,
             labels={"CC[C@H](C)O": "S", S_TOSYLATE: "S", R_AZIDE: "R"},
             choices=[("TsCl and pyridine", None),
                      ("NaN₃", "OH is a poor leaving group, so azide can’t push it out yet."),
                      ("NaOH", "This would only take the hydrogen from some of the alcohol, and O⁻ is an even worse leaving group."),
                      ("H₂SO₄, heat", "Heating with strong acid would remove water and make alkenes.")],
             rule="tosylate", answer=S_TOSYLATE,
             because="TsCl turns OH into a tosylate, which is an excellent leaving group. The C–O bond isn’t broken, so the "
                     "carbon stays S."),
        dict(ask="Here is the tosylate. What goes second?", show=[S_TOSYLATE], over="?", to=R_AZIDE, labels={S_TOSYLATE: "S", R_AZIDE: "R"},
             proof=(["[N-]=[N+]=[N-]", S_TOSYLATE], [[("N1 lone pair", "C3"), ("C3-O1 bond", "O1")]]),
             choices=[("NaN₃ in DMF", None),
                      ("NH₃", "Ammonia would add only one nitrogen. The target has three."),
                      ("KOtBu", "This strong, bulky base would make alkenes."),
                      ("HN₃ and H₂SO₄", "In strong acid there is hardly any azide ion, which is the nucleophile you need.")],
             because="Azide attacks from the back and pushes out the tosylate. One inversion takes S to R.")]),
    dict(chapter="substitution", kind="synthesis", id="plan-ether", title="Plan an ether", parts=[dict(
        ask="Which pair makes this ether best?", show=["COC(C)(C)C"],
        choices=[("KOtBu and CH₃I", None),
                 ("NaOMe and tert-butyl bromide", "Methoxide is a strong base and this bromide is tertiary, so you would get E2 and an alkene."),
                 ("Methanol and tert-butyl alcohol, with NaOH", "OH is a poor leaving group, and base makes it worse."),
                 ("KOtBu and CH₃OH", "Neither one has a leaving group. They would only trade a hydrogen.")],
        proof=(["CC(C)(C)[O-]", "CI"], [[("O1 lone pair", "C5"), ("C5-I1 bond", "I1")]]), answer="COC(C)(C)C",
        because="An ether can be cut on either side of its oxygen. Put the leaving group on the less crowded carbon, so that "
                "SN2 works. Iodomethane can’t eliminate either, because it has only one carbon.")]),

    # Elimination: concepts
    dict(chapter="elimination", kind="concept", id="which-way", title="SN1, SN2, E1 or E2?", parts=[
        dict(ask="Which mechanism is the main one?", show=["CCCCBr"], over="NaCN, DMSO", fixed=True,
             choices=way("SN2", SN1="A primary carbocation is too unstable to form.",
                         E1="A primary carbocation is too unstable to form.",
                         E2="Cyanide is a much better nucleophile than base, and the carbon isn’t crowded."),
             because="A primary carbon, a strong nucleophile that is a fairly weak base, and a polar aprotic solvent: SN2."),
        dict(ask="Which mechanism is the main one?", show=["CCCCBr"], over="KOtBu", fixed=True,
             choices=way("E2", SN1="A primary carbocation is too unstable to form.",
                         SN2="It’s a good guess for a primary carbon, but this base is too bulky to reach it easily.",
                         E1="A primary carbocation is too unstable to form."),
             because="KOtBu is a strong base and too bulky to attack carbon well, so it takes a hydrogen instead, even with a "
                     "primary halide."),
        dict(ask="Which mechanism is the main one?", show=["CC(C)(C)Br"], over="NaOEt, EtOH, heat", fixed=True,
             choices=way("E2", SN1="Ethoxide is a strong base, and it takes a hydrogen before bromide leaves on its own.",
                         SN2="A tertiary carbon is too crowded for attack from the back.",
                         E1="E1 needs a weak base. A strong base like ethoxide doesn’t wait for the carbocation."),
             because="A tertiary carbon can’t do SN2, and a strong base makes E2 faster than SN1 or E1."),
        dict(ask="Which mechanism is the main one?", show=["CC(C)(C)Br"], over="MeOH, 25 °C", fixed=True,
             choices=way("SN1", SN2="A tertiary carbon is too crowded for attack from the back.",
                         E1="Some E1 happens too, but without heat substitution is the main path.",
                         E2="Methanol is a weak base, and E2 needs a strong one."),
             because="A tertiary carbon with a weak nucleophile and weak base gives a carbocation. At low temperature it is "
                     "mostly captured by methanol (SN1), with some alkene from E1."),
        dict(ask="Which mechanism is the main one?", show=["CC(C)Br"], over="NaOEt, EtOH, heat", fixed=True,
             choices=way("E2", SN1="A strong base reacts before a secondary carbocation has a chance to form.",
                         SN2="It does compete, but with a strong base and a secondary halide it is the minor path.",
                         E1="A strong base reacts before a secondary carbocation has a chance to form."),
             because="With a secondary halide, a strong base such as ethoxide gives mostly E2, and heat helps it further."),
        dict(ask="Which mechanism is the main one?", show=["CCC(C)Br"], over="NaSMe, DMF", fixed=True,
             choices=way("SN2", SN1="A polar aprotic solvent and a strong nucleophile favor direct attack.",
                         E1="A strong nucleophile attacks long before a carbocation could form.",
                         E2="MeS⁻ is a much weaker base than ethoxide, so it prefers to attack carbon."),
             because="MeS⁻ is an excellent nucleophile and a weak base. That favors SN2, even at a secondary carbon."),
        dict(ask="Which mechanism is the main one?", show=["CC(C)(C)O"], over="H₂SO₄, heat", fixed=True,
             choices=way("E1", SN1="The bisulfate ion and water are poor nucleophiles, and heat drives the alkene off.",
                         SN2="A tertiary carbon is too crowded for attack from the back.",
                         E2="There is no strong base in concentrated acid."),
             because="Acid turns OH into water, which leaves and gives a tertiary carbocation. With heat and no good "
                     "nucleophile, it loses a hydrogen and becomes an alkene."),
    ]),
    dict(chapter="elimination", kind="concept", id="stable-alkene", title="Alkene stability", parts=[dict(
        ask="Which alkene is the most stable?", drawn=True,
        choices=[("CC=C(C)C", None),
                 ("C=C(C)CC", "Two carbon groups are attached to this double bond. One of the others has three."),
                 ("C=CC(C)C", "Only one carbon group is attached to this double bond, so it is the least stable here.")],
        because="Count the carbon groups attached to the C=C. More groups make a more stable alkene, and this one has three. "
                "That is why small bases usually give the more substituted alkene.")]),
    dict(chapter="elimination", kind="concept", id="anti", title="The shape E2 needs", parts=[
        dict(ask="How are the hydrogen and the leaving group arranged in most E2 reactions?",
             choices=[("In the same plane, pointing opposite ways", None),
                      ("In the same plane, pointing the same way", "This can happen in rigid molecules, but it is usually slower, because the groups bump into each other."),
                      ("At right angles to each other", "The breaking bonds must be parallel to turn into a π bond, so this doesn’t work."),
                      ("It doesn’t matter", "It would for E1, but E2 happens all at once, so the bonds have to line up.")],
             because="This is called anti-periplanar. The two breaking bonds line up, so their electrons can flow into the new "
                     "π bond, and the groups stay out of each other’s way."),
        dict(ask="On a cyclohexane chair, where must the hydrogen and the leaving group be for E2?",
             choices=[("Both axial", None),
                      ("Both equatorial", "Two equatorial bonds on neighboring carbons can’t be anti to each other."),
                      ("One axial and one equatorial", "That puts them about 60° apart, not opposite each other.")],
             because="On neighboring carbons of a chair, only two axial bonds point in exactly opposite directions."),
    ]),
    dict(chapter="elimination", kind="concept", id="e-rates", title="Rates and heat", parts=[
        dict(ask="In an E1 reaction, you double the amount of base. What happens to the rate?", fixed=True,
             choices=[("It stays the same", None),
                      ("It doubles", "That would be E2, where the base is part of the only step."),
                      ("It goes up four times", "The base isn’t in the rate law for E1.")],
             because="The slow step of E1 is the leaving group leaving, just as in SN1. The base comes in afterwards."),
        dict(ask="Why does heat favor elimination over substitution?",
             choices=[("Elimination makes more molecules, so its entropy goes up more", None),
                      ("Heat makes the nucleophile weaker", "Heat doesn’t change which species is the better nucleophile."),
                      ("Elimination gives out more heat", "If it did, heat would push it backwards, not forwards."),
                      ("Substitution stops when it is hot", "It speeds up too, but elimination speeds up more.")],
             because="Elimination usually turns two particles into three, so its entropy change is larger. The entropy term, "
                     "TΔS, counts for more as the temperature rises."),
    ]),

    # Elimination: reagents
    dict(chapter="elimination", kind="reagent", id="less-substituted", title="Make the less substituted alkene", parts=[dict(
        ask="Which reagent gives this as the main alkene?", show=["CCC(C)(C)Br"], over="?", to="C=C(C)CC",
        proof=(["CC(C)(C)[O-]", "[H]CC(C)(CC)Br"], [[("O1 lone pair", "H1"), ("H1-C5 bond", "C5-C6"), ("C6-Br1 bond", "Br1")]]),
        choices=[("KOtBu, heat", None),
                 ("NaOEt, heat", "A small base would mostly give the more substituted alkene, 2-methylbut-2-ene."),
                 ("Methanol", "This would mostly give an ether by SN1, along with some of the more substituted alkene."),
                 ("NaI in acetone", "Iodide is a weak base, so it won’t take a hydrogen.")],
        because="A bulky base can’t easily reach the hydrogens inside the molecule, so it takes one from a CH₃ group on the edge.")]),
    dict(chapter="elimination", kind="reagent", id="more-substituted", title="Make the more substituted alkene", parts=[dict(
        ask="Which reagent gives this as the main product?", show=["CCC(C)(C)Br"], over="?", to="CC=C(C)C",
        proof=(["CC[O-]", "CC([H])C(C)(C)Br"], [[("O1 lone pair", "H1"), ("H1-C4 bond", "C4-C5"), ("C5-Br1 bond", "Br1")]]),
        choices=[("NaOEt, heat", None),
                 ("KOtBu, heat", "This bulky base would mostly give the less substituted alkene, 2-methylbut-1-ene."),
                 ("Methanol, 25 °C", "Without heat or a strong base, most of it would become an ether by SN1."),
                 ("NaCl", "Chloride is a very weak base, so it won’t take a hydrogen.")],
        because="Ethoxide is strong and small, so it can take the inner hydrogen. That leads to the more stable alkene (Zaitsev).")]),
    dict(chapter="elimination", kind="reagent", id="dehydrate", title="From an alcohol to an alkene", parts=[dict(
        ask="Which reagent does this?", show=["OC1CCCCC1"], over="?", to="C1=CCCCC1",
        proof=(["[H]C1CCCCC1O", "[H][OH2+]"], [[("O1 lone pair", "H2"), ("H2-O2 bond", "O2")], [("C6-O1 bond", "O1")],
                                              [("O2 lone pair", "H1"), ("H1-C1 bond", "C1-C6")]]),
        choices=[("H₂SO₄, heat", None),
                 ("NaOH, heat", "Hydroxide would have to leave, and it is too strong a base to be a good leaving group."),
                 ("HBr", "Bromide is a good nucleophile, so this would mostly give bromocyclohexane."),
                 ("NaBr", "Without acid, OH won’t leave.")],
        because="Acid turns OH into water, which can leave. The acid’s partner ions are poor nucleophiles, so a hydrogen is "
                "lost and the alkene forms.")]),

    # Elimination: products
    dict(chapter="elimination", kind="product", id="zaitsev-ring", title="Elimination on a ring", parts=[dict(
        ask="What is the main product?", show=["CC1(Br)CCCCC1"], over="NaOEt, EtOH, heat", to="?", drawn=True,
        proof=(["CC[O-]", "[H]C1CCCCC1(C)Br"], [[("O1 lone pair", "H1"), ("H1-C3 bond", "C3-C8"), ("C8-Br1 bond", "Br1")]]),
        choices=[("CC1=CCCCC1", None),
                 ("C=C1CCCCC1", "This is the less substituted alkene. A bulky base would favor it, but ethoxide is small."),
                 ("CCOC1(C)CCCCC1", "This carbon is tertiary, which is too crowded for SN2."),
                 ("CC1C=CCCC1", "The double bond must include the carbon that bromide left.")],
        because="A tertiary halide and a strong, small base give E2. The hydrogen comes from the ring, which makes the more "
                "substituted alkene.")]),
    dict(chapter="elimination", kind="product", id="butene", title="Three possible alkenes", parts=[dict(
        ask="Which alkene is the main product?", show=["CCC(C)Br"], over="NaOEt, EtOH, heat", to="?", drawn=True,
        labels={"C/C=C/C": "trans", "C/C=C\\C": "cis"},
        choices=[("C/C=C/C", None),
                 ("C/C=C\\C", "This is the right double bond, but its two CH₃ groups are on the same side and crowd each other."),
                 ("C=CCC", "This is the least substituted choice. A small base favors a more substituted alkene.")],
        because="A small base favors the more substituted alkene, but-2-ene. Trans is favored over cis, because its two CH₃ "
                "groups are farther apart.")]),
    dict(chapter="elimination", kind="product", id="anti-ring", title="Which hydrogen can leave?", parts=[dict(
        ask="The CH₃ and Cl are trans. What is the only alkene E2 gives?", show=["C[C@@H]1CCCC[C@H]1Cl"], over="NaOEt, EtOH, heat",
        to="?", drawn=True, labels={"C[C@@H]1CCCC[C@H]1Cl": "trans"},
        proof=(["CC[O-]", "[H]C1CCCC(C)C1Cl"], [[("O1 lone pair", "H1"), ("H1-C3 bond", "C3-C9"), ("C9-Cl1 bond", "Cl1")]]),
        choices=[("CC1C=CCCC1", None),
                 ("CC1=CCCCC1", "It is more substituted, but the hydrogen on that carbon is on the same side as Cl, so it can’t be anti to it."),
                 ("C=C1CCCCC1", "The double bond must include the carbon that chloride left.")],
        because="E2 needs H and Cl on opposite faces. The carbon with the CH₃ group has its H on the same face as Cl, so only "
                "the other neighbor can lose a hydrogen. The shape matters more than Zaitsev’s rule here.")]),
    dict(chapter="elimination", kind="product", id="e-or-z", title="One stereoisomer in, one out", parts=[dict(
        ask="This is the (1R,2R) bromide. Which alkene does E2 give?", show=["C[C@H](c1ccccc1)[C@@H](Br)c1ccccc1"],
        over="NaOEt, EtOH", to="?", drawn=True,
        labels={"C[C@H](c1ccccc1)[C@@H](Br)c1ccccc1": "R", "C/C(=C/c1ccccc1)c1ccccc1": "Z", "C/C(=C\\c1ccccc1)c1ccccc1": "E"},
        proof=(["CC[O-]", "C[C@]([H])(c1ccccc1)[C@@H](Br)c1ccccc1"], [[("O1 lone pair", "H1"), ("H1-C4 bond", "C4-C11"), ("C11-Br1 bond", "Br1")]]),
        choices=[("C/C(=C/c1ccccc1)c1ccccc1", None),
                 ("C/C(=C\\c1ccccc1)c1ccccc1", "Turn the molecule until H and Br point opposite ways, then see which groups end up on the same side."),
                 ("C=C(c1ccccc1)Cc1ccccc1", "The double bond must include the carbon that bromide left.")],
        because="With H and Br pointing opposite ways, the two phenyl rings are on the same side, so the Z alkene forms. The "
                "(1R,2S) bromide would give E instead.")]),

    # Elimination: synthesis
    dict(chapter="elimination", kind="synthesis", id="move-bromine", title="Move a bromine", parts=[
        dict(ask="This takes two steps. What goes first?", show=["CCCCBr"], over="1. ?  2. ?", to="CCC(C)Br",
             proof=(["CC(C)(C)[O-]", "[H]C(CC)CBr"], [[("O1 lone pair", "H1"), ("H1-C5 bond", "C5-C8"), ("C8-Br1 bond", "Br1")]]),
             answer="C=CCC",
             choices=[("KOtBu", None),
                      ("NaOEt", "With a primary halide, this small base mostly does SN2 and makes an ether."),
                      ("HBr", "HBr has nothing to add to yet, because there is no double bond."),
                      ("NaOH in water", "This would mostly make butan-1-ol by SN2.")],
             because="The bulky base does E2 even on a primary halide, and gives but-1-ene."),
        dict(ask="Here is but-1-ene. What goes second?", show=["C=CCC"], over="?", to="CCC(C)Br",
             proof=(["C=CCC", "[H]Br"], [[("C1=C2 bond", "C1-H1"), ("H1-Br1 bond", "Br1")], [("Br1 lone pair", "C2")]]),
             choices=[("HBr", None),
                      ("Br₂", "This would add two bromines, one to each carbon."),
                      ("HBr with peroxides", "Peroxides switch it to a radical reaction, which puts Br back on the end carbon."),
                      ("NaBr", "Bromide alone doesn’t react with an ordinary alkene. It needs an acid to add H⁺ first.")],
             because="H adds to the end carbon and leaves the more stable carbocation, so Br ends up on carbon 2 (Markovnikov).")]),
    dict(chapter="elimination", kind="synthesis", id="add-second-bromine", title="Add a second bromine", parts=[
        dict(ask="This takes two steps. What goes first?", show=["BrC1CCCCC1"], over="1. ?  2. ?", to="Br[C@@H]1CCCC[C@H]1Br",
             labels={"Br[C@@H]1CCCC[C@H]1Br": "trans"},
             proof=(["CC[O-]", "[H]C1CCCCC1Br"], [[("O1 lone pair", "H1"), ("H1-C3 bond", "C3-C8"), ("C8-Br1 bond", "Br1")]]),
             answer="C1=CCCCC1",
             choices=[("NaOEt, heat", None),
                      ("Br₂", "Without a double bond, Br₂ doesn’t add in the dark."),
                      ("NaBr", "This could only swap one bromide for another."),
                      ("H₂SO₄", "Acid turns OH into a leaving group, but there is no OH here.")],
             because="A strong base and heat give E2, which makes cyclohexene. A double bond is what lets you add something new."),
        dict(ask="Here is cyclohexene. What goes second?", show=["C1=CCCCC1"], over="?", to="Br[C@@H]1CCCC[C@H]1Br",
             labels={"Br[C@@H]1CCCC[C@H]1Br": "trans"},
             proof=(["C1=CCCCC1", "BrBr"], [[("C1=C2 bond", "C2-Br1"), ("Br1 lone pair", "C1"), ("Br1-Br2 bond", "Br2")],
                                           [("Br2 lone pair", "C1"), ("C1-Br1 bond", "Br1")]]),
             choices=[("Br₂", None),
                      ("HBr", "This would add only one bromine and take you back to the start."),
                      ("NaBr", "Bromide alone doesn’t react with an ordinary alkene."),
                      ("Br₂ and water", "Water would attack in the second step, so you would get one Br and one OH.")],
             because="Br₂ adds through a bromonium ring, and the second bromide attacks from the back, so the two are trans. "
                     "Both mirror images form.")]),
]
