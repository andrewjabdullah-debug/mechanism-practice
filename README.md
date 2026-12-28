# Mechanism practice

Practice organic chemistry mechanisms by drawing the arrows with your finger or a mouse. When the
arrows are right, the reaction plays. It runs in any modern browser, with nothing to install.

**[Open the site](https://andrewjabdullah-debug.github.io/mechanism-practice/)**

It follows the chapters of a two-semester organic chemistry course. Each chapter can hold five kinds of
problem: concepts, pick the reagent, pick the product, mechanisms, and synthesis. There are 54 problems
so far. Substitution (SN1 and SN2) and elimination (E1 and E2) have all five kinds.

## Accuracy

Every mechanism is worked out by [visualchem](https://github.com/andrewjabdullah-debug/visualchem) from
its starting molecules and arrows. The export stops with an error if a reaction

- gives products other than the ones written out by hand in `reactions.py`,
- gains or loses charge in any step, or
- puts too many electrons around an atom, or leaves one short where it shouldn't be.

For multiple-choice problems, the export

- works out the product with visualchem wherever a mechanism can prove it, including R, S, E and Z,
- checks every R, S, E, Z, cis and trans named in the text against the structure,
- reads every finished drawing back into a structure and compares the two, and
- makes sure exactly one choice is marked right.

Which product or mechanism is the *main* one, and the explanations, are written by hand. A chemistry
instructor hasn't reviewed them yet.

Equivalent answers count as right. If a molecule has several identical atoms, any of them will do.

Found a mistake? Please [open an issue](https://github.com/andrewjabdullah-debug/mechanism-practice/issues).

## Files

- `index.html` is the whole site: the drawing, the checking and the animation.
- `reactions.py` lists the chapters and the mechanisms in them.
- `questions.py` lists the multiple-choice problems. These two are the files to edit.
- `export_puzzles.py` checks the problems and writes `puzzles.js`:

  ```
  pip install rdkit numpy
  python export_puzzles.py path/to/visualchem/src puzzles.js
  ```

- `puzzles.js` is what the site reads. It is generated, so don't edit it by hand.

To try the site on your computer, open `index.html` in a browser.

## License

MIT. Free to use, change and share.
