# Protein Finder
![Protein Finder interface](Protein-Finder-ui.png)

A free, open-source tool that helps researchers find the right experimental
3D structure for a human protein in the RCSB Protein Data Bank (PDB),
without needing to know PDB IDs.

Type a protein name (or an alias like "visfatin") and Protein Finder will:

- identify the exact protein (via UniProt and RCSB PDB), asking you first
  when a name matches more than one protein
- list all of its published experimental structures, page by page
- suggest a good structure to browse first, and explain why
- show what each structure contains: protein chains, small molecules, ions,
  modeled waters, and crystallization records when deposited
- tell you honestly when it cannot verify something, instead of guessing

Everything it shows comes from public metadata in RCSB PDB, PDBe, and
UniProt. Nothing is uploaded anywhere; searches run from your own machine.

## Requirements

- Python 3.10 or newer (standard library only, nothing to install)
- An internet connection

## Run it

Browser interface (recommended):

```
python pdb_finder_ui.py
```

This opens the tool in your default browser. Keep the terminal open while
you use it; stop it with Ctrl+C or the Stop server button.

Command-line version:

```
python pdb_lookup.py hemoglobin
```

## What it is, and what it is not

Protein Finder browses and compares public PDB metadata so you can pick a
structure with confidence. Suggestions are for browsing only, based on the
criterion you choose (finer resolution, more modeled protein, or more
chains), and the tool always says how many entries were compared and why
some were excluded.

It does not dock molecules, screen compound libraries, or predict binding.

## Data sources

- RCSB PDB Search and Data APIs: https://search.rcsb.org / https://data.rcsb.org
- PDBe API: https://www.ebi.ac.uk/pdbe/api
- UniProt: https://www.uniprot.org

## License

MIT, see LICENSE.
