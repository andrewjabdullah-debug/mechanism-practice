# Mechanism practice

Practice organic chemistry mechanisms by drawing the arrows with your finger or a mouse. When the
arrows are right, the reaction plays. It runs in any modern browser, with nothing to install.

**[Open the site](https://andrewjabdullah-debug.github.io/mechanism-practice/)**

It has 20 reactions so far, grouped by topic: substitution and elimination, alkenes, additions to
C=O, carboxylic acid derivatives, enolates and aromatic rings.

## Accuracy

Every puzzle is worked out by [visualchem](https://github.com/andrewjabdullah-debug/visualchem) from
its starting molecules and arrows. The export stops with an error if a reaction

- gives products other than the ones written out by hand in `reactions.py`,
- gains or loses charge in any step, or
- puts too many electrons around an atom, or leaves one short where it shouldn't be.

Equivalent answers count as right. If a molecule has several identical atoms, any of them will do.

Found a mistake? Please [open an issue](https://github.com/andrewjabdullah-debug/mechanism-practice/issues).

## Files

- `index.html` is the whole site: the drawing, the checking and the animation.
- `reactions.py` lists the reactions. This is the file to edit to add one.
- `export_puzzles.py` checks the reactions and writes `puzzles.js`:

  ```
  pip install rdkit numpy
  python export_puzzles.py path/to/visualchem/src puzzles.js
  ```

- `puzzles.js` is what the site reads. It is generated, so don't edit it by hand.

To try the site on your computer, open `index.html` in a browser.

## License

MIT. Free to use, change and share.
