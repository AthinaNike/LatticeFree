# LatticeFree — istruzioni per Claude

Workbench FreeCAD gratuito e open-source (GPL-3.0-or-later, © 2026 Veronica
Massara) che riempie un solido con infill TPMS (Gyroid, Schwarz P, Diamond)
tramite modellazione implicita: guscio, raccordo, controllo di densità,
grading, export della superficie media per FEM.

## Struttura
- `freelattice/engine.py` — tutta la matematica. **Nessuna dipendenza da Qt o
  dalla GUI** (solo numpy, scipy opzionale, FreeCAD opzionale). Deve restare
  così: è il pezzo riusabile in headless/CLI.
- `freelattice/commands.py` — dialogo Qt e orchestrazione FreeCAD
  (`generate()`), importa `FreeCADGui` e PySide.
- `InitGui.py` — registrazione del workbench.
- `Resources/icons/` — icone SVG.
- `tests/` — pytest. `test_engine.py` gira ovunque; `test_freecad_smoke.py`
  solo dove `import FreeCAD` funziona (CI con FreeCAD da conda-forge).

## Comandi
```bash
pip install numpy scipy pytest
python -m pytest -q            # ~15 s, deve essere tutto verde
```

## Regole
- Lavora sempre su un branch `claude/<argomento>` e apri una pull request.
  **Mai push diretti sul branch principale** (`LatticeFree---FreeCAD-workbench`).
- Ogni modifica a `engine.py` deve avere un test in `tests/`. Un bug corretto
  porta con sé il test che lo riproduce.
- Ogni nuovo file Python inizia con
  `# SPDX-License-Identifier: GPL-3.0-or-later`.
- Le tabelle di calibrazione (`cal_t`, `cal_rho`, `c_forma`) e le costanti
  meccaniche sono dati misurati: non cambiarle per far passare un test.
  Se sembrano sbagliate, segnalalo nella PR.
- Le stringhe dell'interfaccia sono in italiano; codice, commenti e commit in
  inglese.
- Non introdurre dipendenze obbligatorie oltre a numpy.

## Stato noto (dicembre 2026)
- Nel repository c'è la **v1.1**. La **v2.0.0** (ottimizzazione topologica,
  libreria materiali, verifica a resistenza, limiti di stampabilità,
  `topopt.py`) esiste sul Mac di Veronica ma non è ancora stata pubblicata.
  Finché `freelattice/topopt.py` non compare nel repo, **non** reimplementare
  quelle funzioni e non fare refactoring estesi di `commands.py`: verrebbero
  sovrascritti.
- `package.xml` manca (c'è solo `package.xml.bak`, ancora con licenza
  LGPL-2.1 e `branch="main"`, mentre il branch reale è
  `LatticeFree---FreeCAD-workbench`). L'Addon Manager di FreeCAD ne ha bisogno.
- Il lattice non è ancora un oggetto parametrico (FeaturePython):
  `generate()` è legato alla GUI e non si può chiamare da `FreeCADCmd`.
- Le costanti di resistenza (σ*/σs = C2·ρ^m, C2=0,30, m=1,5) e la rigidezza di
  Schwarz P e Diamond sono provvisorie: servono prove meccaniche reali, non
  le può decidere il codice.
