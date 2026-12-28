"""What each reagent does, as reaction SMARTS. The export runs these on the starting material and
stops if the product drawn on the site is not among the results. They cover which bonds change and
which carbon reacts, but not wedges and dashes; those are checked with labels such as "trans".
"""

FEWER_H, MORE_H = "[CX3;H0,H1:1]", "[CX3;H1,H2:2]"  # the two ends of an alkene
HALIDE = "[Br,Cl,I]"
CARBONYL = "[C;$([CX3H1]([#6])=O),$([CX3]([#6])([#6])=O):1]=[O:2]"  # aldehyde or ketone

RULES = {
    # Substitution and elimination
    "hydroxide": f"[CX4;!H0:1]{HALIDE}>>[C:1]O",
    "cyanide": f"[CX4;!H0:1]{HALIDE}>>[C:1]C#N",
    "azide": f"[CX4;!H0:1]{HALIDE}>>[C:1]N=[N+]=[N-]",
    "iodide": "[CX4;!H0:1][Br,Cl]>>[C:1]I",
    "thiolate": f"[CX4;!H0:1]{HALIDE}>>[C:1]SC",
    "methylate O": "[O-:1]>>[O+0:1]C",
    "methylate alkyne": "[C-:1]#[C:2]>>[C+0:1](C)#[C:2]",
    "e2": f"[CX4;!H0:1][C:2]{HALIDE}>>[C:1]=[C:2]",
    "e2 twice": f"[C:1]({HALIDE})[C:2]{HALIDE}>>[C:1]#[C:2]",
    "dehydrate": "[CX4;!H0:1][C:2][OH]>>[C:1]=[C:2]",
    # Taking a proton
    "bromide to alkane": "[C:1]Br>>[C:1]",
    "alkoxide": "[C:1][OH:2]>>[C:1][O-:2]",
    "phenoxide": "[c:1][OH:2]>>[c:1][O-:2]",
    "carboxylate": "[C:1](=[O:2])[OH:3]>>[C:1](=[O:2])[O-:3]",
    "add H to carboxylate": "[C:1](=[O:2])[O-:3]>>[C:1](=[O:2])[OH+0:3]",
    "add H to Grignard": "[CH2:1][Mg]Br>>[CH3:1]",
    "acetylide": "[CH:1]#[C:2]>>[C-:1]#[C:2]",
    "kinetic enolate": "[CH2,CH3:1][C:2]([#6:4])=[O:3]>>[C:1]=[C:2]([#6:4])[O-:3]",
    # Alcohols
    "alcohol to bromide": "[CX4:1][OH]>>[C:1]Br",
    "alcohol to chloride": "[CX4:1][OH]>>[C:1]Cl",
    "acetate": "[CX4;!H0:1]OS(=O)(=O)c1ccc(C)cc1>>[C:1]OC(C)=O",
    "tosylate": "[CX4:1][OH:2]>>[C:1][O:2]S(=O)(=O)c1ccc(C)cc1",
    "oxidize to C=O": "[CX4;H1,H2:1][OH:2]>>[C:1]=[O:2]",
    "oxidize to acid": "[CX4;H2:1][OH:2]>>[C:1](=[O:2])O",
    # Alkenes and alkynes
    "add water": f"{FEWER_H}={MORE_H}>>[C:1](O)[C:2]",
    "add water backwards": f"{FEWER_H}={MORE_H}>>[C:1][C:2]O",
    "add HBr": f"{FEWER_H}={MORE_H}>>[C:1](Br)[C:2]",
    "add HBr backwards": f"{FEWER_H}={MORE_H}>>[C:1][C:2]Br",
    "add Br2": "[C:1]=[C:2]>>[C:1](Br)[C:2]Br",
    "bromohydrin": f"{FEWER_H}={MORE_H}>>[C:1](O)[C:2]Br",
    "diol": "[C:1]=[C:2]>>[C:1](O)[C:2]O",
    "epoxide": "[C:1]=[C:2]>>[C:1]1O[C:2]1",
    "cut": "[C:1]=[C:2]>>[C:1]=O.[C:2]=O",
    "hydrogenate": "[C:1]=[C:2]>>[C:1][C:2]",
    "half hydrogenate": "[C:1]#[C:2]>>[C:1]=[C:2]",
    "allylic bromide": "[C:1]=[C:2][CH2,CH3:3]>>[C:1]=[C:2][C:3]Br",
    "tertiary bromide": "[CX4;H1:1]>>[C:1]Br",
    # Carbonyls
    "reduce C=O": f"{CARBONYL}>>[C:1][O:2]",
    "reduce acid": "[CX3:1](=[O:2])[OH]>>[C:1][O:2]",
    "reduce ester": "[CX3:1](=[O:2])[O:3][C:4]>>[C:1][O:2].[O:3][C:4]",
    "ester to aldehyde": "[CX3:1](=[O:2])[O:3][C:4]>>[C:1]=[O:2].[O:3][C:4]",
    "remove C=O": "[CX3:1](=O)([#6:2])[#6:3]>>[C:1]([#6:2])[#6:3]",
    "add methyl": f"{CARBONYL}>>[C:1]([O:2])C",
    "add phenyl": f"{CARBONYL}>>[C:1]([O:2])c1ccccc1",
    "conjugate methyl": "[C:1]=[C:2][C:3]=[O:4]>>[C:1](C)[C:2][C:3]=[O:4]",
    "wittig": f"{CARBONYL}>>[C:1]=C",
    "acetal": f"{CARBONYL}>>[C:1]1OCCO1",
    "make grignard": "[C:1][Br:2]>>[C:1][Mg][Br:2]",
    "grignard and CO2": "[C:1][Mg]Br>>[C:1]C(=O)O",
    "nitrile to acid": "[C:1]#N>>[C:1](=O)O",
    "acid chloride": "[CX3:1](=[O:2])[OH]>>[C:1](=[O:2])Cl",
    "ethyl ester": "[CX3:1](=[O:2])[OH]>>[C:1](=[O:2])OCC",
    "saponify": "[CX3:1](=[O:2])[O:3][C:4]>>[C:1](=[O:2])[O-].[O:3][C:4]",
    # Aromatic rings
    "brominate ring": "[cH:1]>>[c:1]Br",
    "nitrate ring": "[cH:1]>>[c:1][N+](=O)[O-]",
    "ethylate ring": "[cH:1]>>[c:1]CC",
    "acetylate ring": "[cH:1]>>[c:1]C(C)=O",
    "propanoylate ring": "[cH:1]>>[c:1]C(=O)CC",
    "oxidize side chain": "[c:1][CH3]>>[c:1]C(=O)O",
}
