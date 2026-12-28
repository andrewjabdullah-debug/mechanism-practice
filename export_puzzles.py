"""Writes puzzles.js from visualchem reactions. Needs rdkit and numpy, not Manim.

Run: python export_puzzles.py path/to/visualchem/src path/to/puzzles.js
"""
import sys,json,types
from unittest.mock import MagicMock
class Any_(types.ModuleType):
    def __getattr__(s,n):
        if n.startswith('__'): raise AttributeError(n)
        return type(n,(),{})
m=Any_('manim'); mp=types.ModuleType('manimpango'); mp.list_fonts=lambda:[]
import numpy as np
m.UP=np.array([0,1.,0]); m.DOWN=-m.UP; m.smooth=m.linear=lambda t:t
sys.modules['manim']=m; sys.modules['manimpango']=mp
sys.path.insert(0,sys.argv[1])
from visualchem import Reaction
from visualchem.drawing import Mechanism
r2=lambda v:round(float(v),3)+0.
def export(id,reactants,title,task,steps,result,poses=None,**style):
    kw={k:style.pop(k) for k in ('show_h',) if k in style}
    rx=Reaction(*reactants,title=title,result=result,**kw)
    for cap,arrows in steps:
        rx.step(cap)
        for a in arrows: rx.arrow(*a)
    # visualchem lays molecules out side by side. poses stacks them instead, to suit a phone.
    if poses: rx.positions=lambda:[np.array([[x,y,0.] for x,y in p]) for p in poses]
    M=Mechanism(rx,lone_pairs='all',**style); st=M.states
    k=lambda key:f"{key[0]}-{key[1]}"
    out=dict(id=id,title=title,task=task,result=result,products=rx.products,
      atoms=[dict(s=a.symbol,label=a.label if i in M.labelled else None,beside=M.beside[i],name=a.name) for i,a in enumerate(st[0].atoms)],
      states=[],steps=[])
    for i,s in enumerate(st):
        d=M.dressing[i]; w=M.positions[i]
        out['states'].append(dict(
          at=[[r2(v) for v in p] for p in w],
          bonds={k(b):[o,int(M._crowded_side(*b,s,w))] for b,o in s.bonds.items()},
          pairs={str(p):[a,r2(d.pair_angle[p])] for p,a in s.lone_pairs.items() if a in M.show_pairs},
          charges={str(a):[q,r2(d.charge_angle[a])] for a,q in enumerate(s.shown_charges) if q},
          side={str(a):[round(float(v)) for v in h] for a,h in d.h_side.items()},
          wedges={k(b):v for b,v in M.wedges[i].items()},
          labels=[[M.stereo[i][p],list(p),[r2(v) for v in d.label_at[p]]] for p in M.stereo[i]]))
    for i,s in enumerate(M.steps):
        out['steps'].append(dict(caption=s.caption,end=out['states'][i+1],
          path=[[[r2(v) for v in p[:2]] for p in M.motions[i].at(t/16)] for t in range(17)],
          arrows=[dict(source=list(a.source),target=list(a.target),pair=a.pair,bond=list(a.new_bond()) if a.new_bond() else None) for a in s.arrows]))
    return out
PUZZLES=[
 [dict(id='sn2',reactants=["[OH-]","CBr"],title="SN2 substitution",task="Swap bromide for hydroxide.",
  steps=[("Hydroxide attacks from behind as bromide leaves.",[("O1 lone pair","C1"),("C1-Br1 bond","Br1")])],
  result="You made methanol and bromide, and the carbon turned inside out.",show_h="C1")],
 [dict(id='e2',reactants=["[OH-]","[H]CC(C)Br"],title="E2 elimination",task="Use hydroxide as a base to make propene.",
  steps=[("Three electron pairs move at once.",[("O1 lone pair","H1"),("H1-C1 bond","C1-C2"),("C2-Br1 bond","Br1")])],
  result="You made propene, water and bromide.")],
 [dict(id='sn1',reactants=["CC(C)(C)Br","[H]O","O"],title="SN1 substitution",task="Swap bromide for water, one step at a time.",
  steps=[("Bromide leaves first, and a carbocation is left behind.",[("C2-Br1 bond","Br1")]),
   ("Water attacks the flat carbocation.",[("O1 lone pair","C2")]),
   ("A second water takes the extra hydrogen.",[("O2 lone pair","H1"),("H1-O1 bond","O1")])],
  result="You made tert-butyl alcohol, bromide and hydronium.",
  poses=[  # C1 C2 C3 C4 Br1 H1 O1 O2
   [(-1.2,1.1),(-.2,1.1),(-.2,2.1),(.8,1.1),(-.2,.1),(2.1,-.6),(1.1,-.6),(.6,-2)],
   [(-1.066,.6),(-.2,1.1),(-.2,2.1),(.666,.6),(-1.6,-1.2),(.9,-.8),(-.1,-.8),(.6,-2)],
   [(-1.2,1.1),(-.2,1.1),(-.2,2.1),(.8,1.1),(-1.6,-1.2),(.666,-.4),(-.2,.1),(.6,-2)],
   [(-1.2,1.1),(-.2,1.1),(-.2,2.1),(.8,1.1),(-1.6,-1.2),(.6,-1),(-.2,.1),(.6,-2)]])],
 [dict(id='e1',reactants=["[H]CC(C)(C)Br","O"],title="E1 elimination",task="Make an alkene in two steps, with water as the base.",
  steps=[("Bromide leaves first, and a carbocation is left behind.",[("C2-Br1 bond","Br1")]),
   ("Water takes a hydrogen, and the C–H electrons make the double bond.",[("O1 lone pair","H1"),("H1-C1 bond","C1-C2")])],
  result="You made 2-methylpropene, bromide and hydronium.",
  poses=[  # H1 C1 C2 C3 C4 Br1 O1
   [(-.94,-.32),(-.74,.66),(.2,1),(.2,2),(1.2,1),(.2,0),(-.8,-1.9)],
   [(-.666,-.5),(-.666,.5),(.2,1),(.2,2),(1.066,.5),(1.6,-1),(-.666,-1.9)],
   [(-.666,-1),(-.666,.5),(.2,1),(.2,2),(1.066,.5),(1.6,-1),(-.666,-2)]])],
 [dict(id='acyl',reactants=["[OH-]","CC(=O)Cl"],title="Acyl substitution",task="Swap chloride for hydroxide in two steps.",
  steps=[("Hydroxide attacks the carbonyl carbon.",[("O1 lone pair","C2"),("C2=O2 bond","O2")]),
   ("The C=O bond re-forms and chloride leaves.",[("O2 lone pair","C2-O2"),("C2-Cl1 bond","Cl1")])],
  result="You made acetic acid and chloride.")],
 [dict(id='aldol',reactants=["CC(=O)[CH-]C","O=Cc1ccccc1"],title="Aldol addition",task="Join the enolate to the aldehyde.",
  steps=[("The enolate carbon attacks the aldehyde.",[("C3 lone pair","C5"),("C5=O2 bond","O2")])],
  result="You made a new carbon–carbon bond. Adding acid then gives the alcohol.",carbons="lines")],
 # Either bromine, and either carbon, is a right answer. The first variant is the one animated.
 [dict(id='bromination',reactants=["C1=CCCCC1","BrBr"],title="Alkene bromination",task="Add bromine across cyclohexene in two steps.",
  steps=[("The alkene attacks bromine and closes a bromonium ring.",[("C1=C2 bond",f"{x}-{near}"),(near+" lone pair",y),("Br1-Br2 bond",far)]),
   ("Bromide opens the ring from the back.",[(far+" lone pair",z),(z+"-"+near+" bond",near)])],
  notes=[None if near=="Br1" else "Right. Either bromine can react, and this shows the nearer one.",
         None if z=="C1" or near!="Br1" else "Right. Bromide can open either carbon. This shows the lower one, and the upper one gives the mirror image."],
  result="The two bromines end up on opposite faces (trans).",carbons="lines")
  for near,far,x,y,z in (("Br1","Br2","C2","C1","C1"),("Br1","Br2","C1","C2","C1"),("Br1","Br2","C2","C1","C2"),
                         ("Br2","Br1","C2","C1","C1"),("Br2","Br1","C1","C2","C1"))],
]
done=[]
for variants in PUZZLES:
    notes=[v.pop('notes',[None]*len(v['steps'])) for v in variants]
    made=[export(**v) for v in variants]; base=made[0]
    for n,step in enumerate(base['steps']):
        step['alts']=[]; seen=[step['arrows']]
        for v,note in zip(made[1:],notes[1:]):
            arrows=v['steps'][n]['arrows']
            plain=[(a['source'],a['target']) for a in arrows]
            # A second step is only an alternative if the first one went the animated way.
            if n and any(v['states'][n]['bonds'].get(b) is None for b in base['states'][n]['bonds']): continue
            if plain in [[(a['source'],a['target']) for a in s] for s in seen]: continue
            seen.append(arrows); step['alts'].append(dict(arrows=arrows,note=note[n]))
    base['start']=base.pop('states')[0]; done.append(base)
    print(base['id'],base['products'],[len(s['alts']) for s in base['steps']],{str(v['products']) for v in made[1:]})
open(sys.argv[2],'w').write('// Made by export_puzzles.py from visualchem.\nconst PUZZLES=[\n'+',\n'.join(json.dumps(p,separators=(',',':'),ensure_ascii=False) for p in done)+'\n];\n')
