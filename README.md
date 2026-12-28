# Mechanism practice

Practice organic chemistry mechanisms by drawing the arrows with your finger or a mouse. When the
arrows are right, the reaction plays. It runs in any modern browser, with nothing to install.

Seven puzzles so far: SN2, E2, SN1, E1, acyl substitution, aldol addition and alkene bromination.

## Files

- `index.html` is the whole site: the drawing, the checking and the animation.
- `puzzles.js` holds the puzzles. It is generated, so don't edit it by hand.
- `export_puzzles.py` makes `puzzles.js` from [visualchem](https://github.com/andrewjabdullah-debug/visualchem)
  reactions. To add a puzzle, add it to `PUZZLES` in that file and run:

  ```
  pip install rdkit numpy
  python export_puzzles.py path/to/visualchem/src puzzles.js
  ```

To try the site on your computer, open `index.html` in a browser.
