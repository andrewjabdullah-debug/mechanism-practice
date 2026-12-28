# Mechanism practice

Practice organic chemistry mechanisms by drawing the arrows with your finger or a mouse. When the
arrows are right, the reaction plays. It runs in any modern browser, with nothing to install.

**[Open the site](https://andrewjabdullah-debug.github.io/mechanism-practice/)**

It follows the chapters of a two-semester organic chemistry course. Each chapter can hold five kinds of
problem: concepts, pick the reagent, pick the product, mechanisms, and synthesis. There are 153 problems
so far. The first six chapters are filled: Structure and bonding, Acids and bases, Alkanes and cycloalkanes,
Stereochemistry, Substitution, and Elimination.

- **Shuffle** gives random problems from the chapters and types you pick.
- **Synthesis** has routes of up to four steps that combine several chapters.
- **Learn** has a guide to 40 reagents, and 62 molecules to name.

## Accuracy

Every mechanism is worked out by [visualchem](https://github.com/andrewjabdullah-debug/visualchem) from
its starting molecules and arrows. The export stops with an error if a reaction

- gives products other than the ones written out by hand in `reactions.py`,
- gains or loses charge in any step, or
- puts too many electrons around an atom, or leaves one short where it shouldn't be.

For multiple-choice problems, the export

- works out the product with visualchem wherever a mechanism can prove it, including R, S, E and Z,
- checks every R, S, E, Z, cis and trans named in the text against the structure,
- reads every finished drawing back into a structure and compares the two,
- makes sure exactly one choice is marked right,
- calculates or looks up the answer wherever it can (`facts.py`): lone pairs, formal charge, hybridization,
  formulas, resonance forms, isomers, conjugate acids and bases, pKa and boiling points,
- does the same for shapes (`shapes.py`): alkane names, strain in Newman projections and chairs, stereocenters,
  R and S, meso compounds, how two molecules are related, and syn and anti addition, and
- draws chairs, Newman projections and Fischer projections from 3D positions (`figures.py`), and works out
  from the same positions which molecule each one is.

For the Learn section and the synthesis routes, the export

- reads every accepted name with [OPSIN](https://github.com/dan2097/opsin) and compares it with the drawn molecule, and
- runs a written rule for each reagent (`rules.py`) on the starting material and compares the product.

Which product or mechanism is the *main* one, and the explanations, are written by hand. A chemistry
instructor hasn't reviewed them yet.

Equivalent answers count as right. If a molecule has several identical atoms, any of them will do.

Found a mistake? Please [open an issue](https://github.com/andrewjabdullah-debug/mechanism-practice/issues).

## Files

- `index.html` is the whole site: the drawing, the checking and the animation.
- `reactions.py` lists the chapters and the mechanisms in them.
- `basics.py`, `alkanes.py`, `stereochemistry.py` and `questions.py` list the other problems, one or two chapters each.
- `synthesis.py` lists the synthesis routes, and `rules.py` says what each reagent does.
- `learn.py` holds the reagents guide and the molecules to name.
- `export_puzzles.py` checks the problems and writes `puzzles.js`:

  ```
  pip install rdkit numpy py2opsin   # py2opsin needs Java
  python export_puzzles.py path/to/visualchem/src puzzles.js
  ```

- `puzzles.js` is what the site reads. It is generated, so don't edit it by hand.

To try the site on your computer, open `index.html` in a browser.

## License

MIT. Free to use, change and share.
