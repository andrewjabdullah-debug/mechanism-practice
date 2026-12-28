"""The Synthesis section: routes that combine reactions from several chapters.

Each route is (chapter, id, title, target, steps). Each step is
(starting material, its name, choices, because, rule). Choices and because work as in questions.py.
The rule is from rules.py. The export stops unless it turns each step's starting material into the
next one's, and the last one's into the target.
"""

ROUTES = [
    ("short-routes", "make-methyl-ether", "From an alcohol to an ether", "CCCCOC", [
        ("CCCCO", "butan-1-ol", [
            ("NaH", None),
            ("CH₃I", "The alcohol itself is a weak nucleophile, so this would be very slow. Make it stronger first."),
            ("H₂SO₄, heat", "This would remove water, or join two molecules of the alcohol to each other."),
            ("PCC", "This would oxidize the alcohol to an aldehyde.")],
         "NaH takes the hydrogen from OH and leaves an alkoxide, which is a strong nucleophile.", "alkoxide"),
        ("CCCC[O-]", "the alkoxide", [
            ("CH₃I", None),
            ("CH₃OH", "Methanol has no leaving group. It would only give its hydrogen back to the alkoxide."),
            ("CH₃MgBr", "This is another strong base and nucleophile. You need a carbon with a leaving group."),
            ("H₃O⁺", "This would take you back to the alcohol.")],
         "The alkoxide pushes out iodide by SN2. This is a Williamson ether synthesis.", "methylate O")]),
    ("short-routes", "one-more-carbon", "One more carbon", "CCCCC(=O)O", [
        ("CCCCBr", "1-bromobutane", [
            ("NaCN, DMSO", None),
            ("NaOH", "This would make butan-1-ol, which has only four carbons. Count the carbons in the target."),
            ("KOtBu", "This would make but-1-ene."),
            ("H₂CrO₄", "There is no alcohol here to oxidize, and the target has one more carbon.")],
         "The target has five carbons and you start with four. Cyanide adds exactly one, by SN2.", "cyanide"),
        ("CCCCC#N", "the nitrile", [
            ("H₃O⁺, H₂O, heat", None),
            ("LiAlH₄, then H₂O", "This would reduce the nitrile to an amine."),
            ("PCC", "PCC oxidizes alcohols. It doesn’t change a nitrile."),
            ("NaBH₄", "This is too mild to react with a nitrile, and you need more bonds to oxygen, not fewer.")],
         "Hot aqueous acid turns a nitrile into an amide and then into a carboxylic acid.", "nitrile to acid")]),
    ("short-routes", "alkene-to-aldehyde", "From an alkene to an aldehyde", "CCCCC=O", [
        ("CCCC=C", "pent-1-ene", [
            ("1. BH₃·THF  2. H₂O₂, NaOH", None),
            ("H₂O, H₂SO₄", "This puts OH on carbon 2 (Markovnikov), and the target has its oxygen on carbon 1."),
            ("1. O₃  2. Me₂S", "This cuts the double bond, so you would lose a carbon."),
            ("mCPBA", "This makes an epoxide, which doesn’t lead simply to the aldehyde.")],
         "Hydroboration–oxidation puts OH on the end carbon (anti-Markovnikov).", "add water backwards"),
        ("CCCCCO", "pentan-1-ol", [
            ("PCC, CH₂Cl₂", None),
            ("Na₂Cr₂O₇, H₂SO₄, H₂O", "This doesn’t stop at the aldehyde. It goes on to pentanoic acid."),
            ("NaBH₄", "This is a reducer. Going from an alcohol to an aldehyde is an oxidation."),
            ("H₂SO₄, heat", "This would remove water and make an alkene again.")],
         "PCC works without water, so a primary alcohol stops at the aldehyde.", "oxidize to C=O")]),
    ("short-routes", "ketone-to-tertiary", "Build a tertiary alcohol", "CCC(C)(C)O", [
        ("CCC(C)O", "butan-2-ol", [
            ("PCC, CH₂Cl₂", None),
            ("CH₃MgBr", "The OH group would destroy the Grignard reagent by giving it a hydrogen."),
            ("CH₃I", "This wouldn’t add a carbon to the chain. At best, a methyl would end up on oxygen."),
            ("H₂SO₄, heat", "This would remove water and make but-2-ene.")],
         "To add a carbon group, you need a C=O for it to attack. Oxidizing the alcohol makes one.", "oxidize to C=O"),
        ("CCC(C)=O", "butan-2-one", [
            ("1. CH₃MgBr  2. H₃O⁺", None),
            ("1. NaBH₄  2. H₃O⁺", "This would take you back to butan-2-ol."),
            ("CH₃OH, H⁺", "Methanol adds through its oxygen, so you wouldn’t get a new C–C bond."),
            ("Ph₃P=CH₂", "This adds a carbon, but it makes an alkene and not an alcohol.")],
         "The methyl of the Grignard reagent attacks C=O, and acid then gives the oxygen its hydrogen.", "add methyl")]),
    ("short-routes", "move-oh", "Move an OH group", "C[C@@H]1CCCC[C@H]1O", [
        ("CC1(O)CCCCC1", "1-methylcyclohexan-1-ol", [
            ("H₂SO₄, heat", None),
            ("PCC", "A tertiary alcohol has no hydrogen on its C–OH carbon, so it can’t be oxidized this way."),
            ("NaOH", "This only takes some of the hydrogen from OH, and nothing else happens."),
            ("NaBH₄", "There is nothing here for it to reduce.")],
         "Removing water makes a double bond, and a double bond lets you put OH somewhere new.", "dehydrate"),
        ("CC1=CCCCC1", "1-methylcyclohexene", [
            ("1. BH₃·THF  2. H₂O₂, NaOH", None),
            ("H₂O, H₂SO₄", "This would put OH back where it started (Markovnikov)."),
            ("1. Hg(OAc)₂, H₂O  2. NaBH₄", "This is Markovnikov too, so OH would go back to where it started."),
            ("OsO₄, NMO", "This adds two OH groups, and the target has one.")],
         "Hydroboration puts OH on the less substituted carbon. H and OH add to the same face, which leaves OH and CH₃ "
         "trans. Both mirror images form.", "add water backwards")]),
    ("short-routes", "order-on-the-ring", "Two groups on a ring", "O=[N+]([O-])c1cccc(Br)c1", [
        ("c1ccccc1", "benzene", [
            ("HNO₃, H₂SO₄", None),
            ("Br₂, FeBr₃", "Bromine sends the next group to the ortho and para positions, and this target is meta."),
            ("Br₂", "Without a catalyst, bromine doesn’t react with benzene."),
            ("NBS, light", "NBS needs a C–H next to the ring, and benzene has none.")],
         "The target is meta, so the first group must be the one that directs to meta. That is NO₂.", "nitrate ring"),
        ("O=[N+]([O-])c1ccccc1", "nitrobenzene", [
            ("Br₂, FeBr₃, heat", None),
            ("HBr", "HBr isn’t an electrophile that a benzene ring can attack to gain Br."),
            ("Br₂", "Without a catalyst, this ring doesn’t react. NO₂ makes it even slower than benzene."),
            ("NaBr", "Bromide is a nucleophile, and this ring needs an electrophile.")],
         "NO₂ slows the ring down, so it takes heat, and it sends Br to the meta position.", "brominate ring")]),
    ("short-routes", "straight-chain", "A straight chain on a ring", "CCCc1ccccc1", [
        ("c1ccccc1", "benzene", [
            ("CH₃CH₂COCl, AlCl₃", None),
            ("CH₃CH₂CH₂Cl, AlCl₃", "A hydride shift would mostly give the branched chain, isopropylbenzene."),
            ("CH₃CH₂CH₂MgBr", "This is a nucleophile, and so is the ring. They don’t react."),
            ("CH₃CH₂CHO, H₂SO₄", "An aldehyde wouldn’t stop at one ring, and it doesn’t give this chain.")],
         "Acylation can’t rearrange, so the three carbons go on in a straight line. The C=O comes off next.", "propanoylate ring"),
        ("CCC(=O)c1ccccc1", "the ketone", [
            ("Zn(Hg), HCl", None),
            ("NaBH₄", "This would stop at the alcohol."),
            ("H₂CrO₄", "This is an oxidizer. You need to remove oxygen."),
            ("1. CH₃MgBr  2. H₃O⁺", "This would add another carbon and leave an OH.")],
         "This is the Clemmensen reduction. It turns the C=O into CH₂. The Wolff–Kishner reduction (N₂H₄, KOH, heat) does too.",
         "remove C=O")]),

    ("long-routes", "move-down-the-chain", "From an alkane to a primary bromide", "CC(C)CBr", [
        ("CC(C)C", "2-methylpropane", [
            ("Br₂, light", None),
            ("HBr, ROOR", "This adds to a double bond, and there isn’t one yet."),
            ("NaBr", "An alkane has no leaving group, so bromide can’t attack it."),
            ("Br₂, FeBr₃", "This is for benzene rings.")],
         "An alkane only reacts by radicals. Bromine picks the hydrogen that leaves the most stable radical, the tertiary one.",
         "tertiary bromide"),
        ("CC(C)(C)Br", "tert-butyl bromide", [
            ("NaOEt, EtOH, heat", None),
            ("NaBr", "This would only swap one bromide for another."),
            ("H₂O", "This would mostly make an alcohol by SN1."),
            ("HBr, ROOR", "This needs a double bond to add to.")],
         "A strong base and a tertiary halide give E2. Now there is a double bond to work with.", "e2"),
        ("C=C(C)C", "2-methylpropene", [
            ("HBr, ROOR", None),
            ("HBr", "This would put Br back on the tertiary carbon (Markovnikov)."),
            ("Br₂", "This would add two bromines."),
            ("NBS, light", "This would put Br next to the double bond and keep the double bond.")],
         "With peroxides, HBr adds by radicals, so Br goes to the end carbon (anti-Markovnikov).", "add HBr backwards")]),
    ("long-routes", "cis-alkene", "Lengthen an alkyne, then make a cis alkene", "C/C=C\\CC", [
        ("CCC#C", "but-1-yne", [
            ("NaNH₂", None),
            ("NaOH", "Hydroxide is too weak a base to take a hydrogen from an alkyne."),
            ("CH₃I", "The alkyne isn’t a nucleophile yet. Take its hydrogen first."),
            ("H₂, Lindlar", "This makes but-1-ene, and then you can’t easily add the extra carbon.")],
         "The target has five carbons, so you need a new C–C bond. NaNH₂ makes the acetylide, a carbon nucleophile.", "acetylide"),
        ("CCC#[C-]", "the acetylide", [
            ("CH₃I", None),
            ("CH₃OH", "Methanol would just give the acetylide its hydrogen back."),
            ("(CH₃)₃CBr", "A tertiary halide would undergo E2, and it has too many carbons."),
            ("CH₃MgBr", "This is a nucleophile too. You need a carbon with a leaving group.")],
         "The acetylide attacks iodomethane by SN2, which adds one carbon.", "methylate alkyne"),
        ("CC#CCC", "pent-2-yne", [
            ("H₂, Lindlar", None),
            ("Na, NH₃", "This would make the trans alkene."),
            ("H₂, Pd/C", "This would go all the way to pentane."),
            ("NaBH₄", "This reduces C=O groups, not alkynes.")],
         "Lindlar’s catalyst adds both hydrogens to the same face and stops at the alkene, so it is cis.", "half hydrogenate")]),
    ("long-routes", "alkene-to-alkyne", "From an alkene to a longer alkyne", "CC#CCC", [
        ("C=CCC", "but-1-ene", [
            ("Br₂", None),
            ("HBr", "One leaving group can only give one double bond. You need two for a triple bond."),
            ("NaNH₂", "There is no leaving group yet, so E2 can’t happen."),
            ("H₂, Pd/C", "This removes the double bond, which is the wrong direction.")],
         "Br₂ puts a leaving group on each carbon of the double bond.", "add Br2"),
        ("BrCC(Br)CC", "1,2-dibromobutane", [
            ("1. NaNH₂ (excess)  2. H₂O", None),
            ("NaOH, room temperature", "This isn’t strong enough to finish the second elimination."),
            ("H₂SO₄, heat", "Acid helps OH to leave, but there is none here."),
            ("NaI, acetone", "This doesn’t remove any hydrogen, so it can’t make a triple bond.")],
         "Two E2 reactions make the triple bond. The strong base also takes the end hydrogen, and water puts it back.", "e2 twice"),
        ("CCC#C", "but-1-yne", [
            ("1. NaNH₂  2. CH₃I", None),
            ("CH₃I", "The alkyne needs to lose its hydrogen before it can attack."),
            ("1. CH₃MgBr  2. H₃O⁺", "The Grignard reagent would take the hydrogen, and acid would put it back."),
            ("CH₃OH, H₂SO₄", "This wouldn’t make a new C–C bond.")],
         "NaNH₂ makes the acetylide, which attacks iodomethane by SN2.", "acetylide, then methylate alkyne")]),
    ("long-routes", "halide-to-ester", "From a bromide to an ester", "CCCC(=O)OCC", [
        ("CCCBr", "1-bromopropane", [
            ("Mg, ether", None),
            ("NaOEt", "This would make an ether, without the extra carbon you need."),
            ("CO₂", "CO₂ is an electrophile, and so is this carbon. They don’t react."),
            ("H₂CrO₄", "There is no alcohol here to oxidize.")],
         "Magnesium turns the carbon from an electrophile into a nucleophile.", "make grignard"),
        ("CCC[Mg]Br", "the Grignard reagent", [
            ("1. CO₂  2. H₃O⁺", None),
            ("H₂O", "Water would destroy the Grignard reagent and leave propane."),
            ("1. CH₂O  2. H₃O⁺", "Formaldehyde adds one carbon too, but it gives an alcohol. You would then need to oxidize it."),
            ("CH₃CH₂OH", "The OH would destroy the Grignard reagent.")],
         "The Grignard reagent attacks CO₂, which adds one carbon and gives a carboxylic acid.", "grignard and CO2"),
        ("CCCC(=O)O", "butanoic acid", [
            ("CH₃CH₂OH, H₂SO₄, heat", None),
            ("NaOEt", "The base would just take the hydrogen from the acid, and a carboxylate doesn’t react further."),
            ("LiAlH₄, then H₃O⁺", "This would reduce the acid to an alcohol."),
            ("CH₃CH₂MgBr", "The acid’s hydrogen would destroy the Grignard reagent.")],
         "An acid and an alcohol, with a strong acid as the catalyst, give an ester. This is Fischer esterification.", "ethyl ester")]),
    ("long-routes", "ring-route", "Four steps around a ring", "CC1(O)CCCCC1", [
        ("BrC1CCCCC1", "bromocyclohexane", [
            ("NaOEt, EtOH, heat", None),
            ("PCC", "PCC oxidizes alcohols, and there is no OH here yet."),
            ("CH₃MgBr", "Grignard reagents don’t usually do SN2 with ordinary alkyl halides."),
            ("H₂SO₄, heat", "Acid helps OH to leave, but there is none here.")],
         "E2 gives cyclohexene, which can be turned into an alcohol. A direct SN2 with hydroxide would be mostly elimination anyway.",
         "e2"),
        ("C1=CCCCC1", "cyclohexene", [
            ("H₂O, H₂SO₄", None),
            ("OsO₄, NMO", "This adds two OH groups."),
            ("H₂, Pd/C", "This gives cyclohexane, which is hard to use for anything."),
            ("1. O₃  2. Me₂S", "This would cut the ring open.")],
         "Adding water makes cyclohexanol. Both ends of this double bond are the same, so hydroboration would work too.", "add water"),
        ("OC1CCCCC1", "cyclohexanol", [
            ("PCC, CH₂Cl₂", None),
            ("CH₃MgBr", "The OH would destroy the Grignard reagent. You need a C=O first."),
            ("NaBH₄", "This is a reducer, and an alcohol can’t be reduced this way."),
            ("CH₃I", "This wouldn’t put a carbon on the ring.")],
         "Oxidizing the alcohol gives cyclohexanone, and its C=O carbon can be attacked.", "oxidize to C=O"),
        ("O=C1CCCCC1", "cyclohexanone", [
            ("1. CH₃MgBr  2. H₃O⁺", None),
            ("1. NaBH₄  2. H₃O⁺", "This would take you back to cyclohexanol."),
            ("Ph₃P=CH₂", "This gives an alkene, not an alcohol."),
            ("CH₃I", "Without a base, iodomethane doesn’t react with a ketone.")],
         "The methyl group attacks C=O, and acid gives the oxygen its hydrogen.", "add methyl")]),
]

COUNT = {2: "two", 3: "three", 4: "four"}
ORDER = ["first", "second", "third", "fourth"]


def question(chapter, id, title, target, steps):
    parts = []
    for n, (start, name, choices, because, rule) in enumerate(steps):
        left = len(steps) - n
        lead = f"This takes {COUNT[len(steps)]} steps." if n == 0 else f"Now you have {name}."
        parts.append(dict(
            ask=f"{lead} What goes {ORDER[n]}?", show=[start], to=target, choices=choices, because=because, rule=rule,
            over="?" if left == 1 else "  ".join(f"{k + 1}. ?" for k in range(n, len(steps))),
            answer=steps[n + 1][0] if left > 1 else target))
    return dict(chapter=chapter, kind="synthesis", id=id, title=title, parts=parts)


SYNTHESIS = [question(*route) for route in ROUTES]
