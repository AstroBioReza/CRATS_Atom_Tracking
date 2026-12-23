<img width="600" height="450" alt="CRATS LOGO" src="https://github.com/user-attachments/assets/f1a6df74-820b-45a6-a508-22aaaea18157" />

# CRATS: Chemical Reaction Atom Tracking System

## Table of Contents
1. [Overview](#overview)
2. [Installation](#installation)
3. [Which Script to Run](#which-script-to-run)
4. [What This Code Does](#what-this-code-does)
5. [System Architecture](#system-architecture)
6. [Step-by-Step Workflow](#step-by-step-workflow)
7. [Key Components](#key-components)
8. [Input Requirements](#input-requirements)
9. [Command-Line Options](#command-line-options)
10. [Output Results](#output-results)
11. [Batch Processing](#batch-processing)
12. [SMILES Mode (Remapping Reaction SMILES)](#smiles-mode-remapping-reaction-smiles)
13. [Error Handling](#error-handling)
14. [Technical Details](#technical-details)
15. [Usage Examples](#usage-examples)
16. [Troubleshooting](#troubleshooting)
17. [Known Limitations](#known-limitations)
18. [Citation and Credits](#citation-and-credits)
19. [How to Cite](#how-to-cite)

---

## Overview

CRATS is an **automated atom mapping and atom tracking tool** for chemical reactions. It answers a basic question in chemistry: *"Where does a specific atom in a reactant molecule end up after a chemical reaction?"*

CRATS has **two modes**:

| Mode | Input | What it does |
|---|---|---|
| **Compound ID mode** (default) | Reactions written with compound IDs, e.g. `C00031 + C00002 <=> C00668 + C00008` | Looks up each compound's structure, picks one atom in one substrate, maps the reaction and reports which product that atom ends up in |
| **SMILES mode** (`--smiles`) | Reaction SMILES (mapped or unmapped) | Remap-only: maps every atom of the whole reaction and writes the mapped reaction SMILES. No atom tracking |

### Real-World Application
Take the hexokinase reaction:
```
D-Glucose + ATP <=> D-Glucose 6-phosphate + ADP
C00031    + C00002 <=> C00668              + C00008
```

In compound ID mode, CRATS can:
- Select a specific atom in one substrate (by default the most connected atom of the largest substrate)
- Map the reaction with an AI-based atom mapper
- Report which product contains that atom
- Optionally remove "cofactor" molecules (ATP, NAD⁺, CoA, ...) that are not the focus of the transformation

---

## Installation

CRATS needs **RDKit, pandas, matplotlib, filelock, RXNMapper** and, for very large reactions, **localmapper**.

localmapper depends on the graph library **DGL**, which pins old versions of several packages. The simplest way is a separate conda environment. These versions were tested on Windows (CPU only):

```powershell
conda create -y -n crats python=3.10
conda activate crats
python -m pip install "torch==2.3.0" --index-url https://download.pytorch.org/whl/cpu
python -m pip install -r crats_environment.txt
```

`crats_environment.txt` (in this folder) lists the pinned versions and why each pin is needed:

| Package | Version | Why |
|---|---|---|
| torch | 2.3.0 | DGL 2.2.1 supports PyTorch up to 2.3.0 |
| dgl | 2.2.1 | Last DGL release with Windows builds; required by localmapper |
| torchdata | 0.8.0 | DGL 2.2.1 imports `torchdata.datapipes`, removed in later releases |
| numpy | < 2 | PyTorch 2.3 was built against NumPy 1.x |
| transformers | < 4.47 | transformers 5.x needs PyTorch ≥ 2.6 (used by RXNMapper) |
| setuptools | < 81 | localmapper imports `pkg_resources`, removed in setuptools 81 |
| pyyaml, pydantic | any | Needed by DGL |
| ipython | any | The script imports RDKit's IPython drawing helpers |
| rxnmapper, localmapper, rdkit, pandas, matplotlib, filelock | see file | Core dependencies |

When installing anything else into this environment, pass the file as a constraint (`pip install -c crats_environment.txt ...`) so pip does not upgrade PyTorch or transformers and break the mappers.

> If localmapper is not installed, CRATS still runs; reactions that are too long for RXNMapper are then reported as errors (`rxnmapper_failed_no_fallback`).

**Windows/PowerShell note:** the script name contains brackets, so quote it:
```powershell
python "AtomTracking(Enhanced).py" ...
```
Adding `-W ignore` after `python` hides the libraries' deprecation warnings.

---

## Which Script to Run

| Your input | What you want | Run |
|---|---|---|
| **One** reaction written with compound IDs | Atom tracking | `AtomTracking(Enhanced).py INPUT.csv --row_index N` |
| **Many** reactions written with compound IDs | Atom tracking | `run_atomtracking.py INPUT.csv -o OUTPUT.csv` |
| Reaction **SMILES** (mapped or unmapped) | Remap whole reactions | `AtomTracking(Enhanced).py INPUT.csv -o OUTPUT.csv --smiles` |

Why: compound ID mode processes **one row per run**, so `run_atomtracking.py` starts it once per row. SMILES mode already processes **every row in one run** and loads the mapping models once. Do not use `run_atomtracking.py` for SMILES input: it would reload the models for every row.

---

## What This Code Does

### Primary Function (compound ID mode)
Each run processes **one reaction** (one row of the input CSV):

1. **Reads a reaction** from a CSV file (default `CBRdb_R.csv`, or the file you name)
2. **Converts compound IDs to chemical structures** (SMILES) using `CBRdb_C.csv`
3. **Optionally removes cofactors** (static list and/or compounds on both sides)
4. **Selects one substrate molecule** based on your criteria
5. **Picks a specific atom** in that molecule (the most connected one)
6. **Maps atoms** across the reaction (selected substrate against all products)
7. **Tracks the atom** to find which product it becomes part of
8. **Writes one result row** to the output CSV, or to `Error Reactions.csv` if it fails

### Two Atom Mappers
- **RXNMapper**: primary, transformer-based mapper; limited to 512 tokens per reaction
- **localmapper**: fallback, used only when a reaction is over RXNMapper's token limit

---

## System Architecture

```
┌─────────────────────────────────────────────────────────────┐
│                    INPUT DATA FILES                         │
├─────────────────────────────────────────────────────────────┤
│ 1. INPUT.csv (default CBRdb_R.csv) - Reaction equations     │
│ 2. CBRdb_C.csv                     - Compound ID → SMILES   │
└─────────────────────────────────────────────────────────────┘
                           ↓
┌─────────────────────────────────────────────────────────────┐
│              PREPROCESSING & CANONICALIZATION               │
├─────────────────────────────────────────────────────────────┤
│ • Parse reaction sides (substrates <=> products)            │
│ • Drop stoichiometric coefficients (2, n, m, ...)           │
│ • Build/load canonical SMILES index (CBRdb_CanonicalIndex)  │
└─────────────────────────────────────────────────────────────┘
                           ↓
┌─────────────────────────────────────────────────────────────┐
│                  COFACTOR HANDLING (Optional)               │
├─────────────────────────────────────────────────────────────┤
│ Dynamic: Remove compounds appearing on both sides           │
│ Static:  Remove 51 listed cofactors (ATP, NAD(P)H, CoA, ...)│
└─────────────────────────────────────────────────────────────┘
                           ↓
┌─────────────────────────────────────────────────────────────┐
│                    SUBSTRATE SELECTION                      │
├─────────────────────────────────────────────────────────────┤
│ Choose ONE substrate molecule:                              │
│ • Most heavy atoms (default)                                │
│ • Most chiral centers (--highest_CCC)                       │
│ • Fewest chiral centers (--lowest_CCC)                      │
└─────────────────────────────────────────────────────────────┘
                           ↓
┌─────────────────────────────────────────────────────────────┐
│                      ATOM SELECTION                         │
├─────────────────────────────────────────────────────────────┤
│ Pick the atom with the highest degree (most bonds)          │
│ Label it with atom map number 1                             │
└─────────────────────────────────────────────────────────────┘
                           ↓
┌─────────────────────────────────────────────────────────────┐
│                      ATOM MAPPING                           │
├─────────────────────────────────────────────────────────────┤
│ Selected substrate >> all products                          │
│ Try RXNMapper first                                         │
│   ↓ (only if over the 512-token limit)                      │
│ Fallback to localmapper                                     │
│   ↓                                                         │
│ Result: reaction with numbered atoms                        │
└─────────────────────────────────────────────────────────────┘
                           ↓
┌─────────────────────────────────────────────────────────────┐
│                     ATOM TRACKING                           │
├─────────────────────────────────────────────────────────────┤
│ 1. Determine the tracked atom's map number in the reactant  │
│ 2. Find that number in the products                         │
│ 3. Identify which product molecule contains it              │
│ 4. Convert that product back to a compound ID               │
└─────────────────────────────────────────────────────────────┘
                           ↓
┌─────────────────────────────────────────────────────────────┐
│                    OUTPUT RESULTS                           │
├─────────────────────────────────────────────────────────────┤
│ Success → one row in OUTPUT.csv (default AtomTracking.csv)  │
│ Failure → one row in "Error Reactions.csv"                  │
│ Optional: reaction image (--visualize)                      │
└─────────────────────────────────────────────────────────────┘
```

---

## Step-by-Step Workflow

### Step 1: Initialize and Load Data

```python
args = parser.parse_args()

reactions_file = args.reactions_file       # first argument, default 'CBRdb_R.csv'
molecule_reference_file = 'CBRdb_C.csv'    # compound structures (fixed name)
```

**Example data:**
```csv
# INPUT.csv (e.g. CBRdb_R.csv)
id,reaction
RXN0001,C00031 + C00002 <=> C00668 + C00008

# CBRdb_C.csv
compound_id,smiles
C00031,OC[C@H]1OC(O)[C@H](O)[C@@H](O)[C@@H]1O
C00002,Nc1ncnc2c1ncn2[C@@H]1O[C@H](COP(=O)(O)OP(=O)(O)OP(=O)(O)O)[C@@H](O)[C@H]1O
```

---

### Step 2: Select the Reaction

```python
selected_row = df_input_reactions.iloc[args.row_index]
selected_id = selected_row['id']           # e.g. "RXN0001"
raw_reaction = selected_row['reaction']    # e.g. "C00031 + C00002 <=> C00668 + C00008"
```

The script processes **one reaction per run**. For many reactions use [`run_atomtracking.py`](#batch-processing).

---

### Step 3: Parse Reaction Sides and Remove Coefficients

The reaction must contain `<=>`. Each side is split on `+`, and the last word of each term is taken as the compound ID, which drops coefficients:

```
2 C00031 + n C00002 <=> C00668 + C00008
substrate_ids = ['C00031', 'C00002']
product_ids   = ['C00668', 'C00008']
```

A cleaned copy of the equation without coefficients is stored as `reaction_no_stoich` in the output.

---

### Step 4: Handle Cofactors (Optional)

#### Option A: Dynamic (`--dynamic_cofactors`)
Removes any compound ID that appears on **both** sides:
```
Before: C00631 + C00001 <=> C00074 + C00001     (2-phosphoglycerate + H2O <=> PEP + H2O)
After:  C00631 <=> C00074
```

#### Option B: Static (`--static_cofactors`)
Removes the 51 compounds in the script's `cofactor_ids` list from both sides (matched by canonical SMILES). The list contains nucleotide and redox cofactors and vitamins: ATP, ADP, AMP, CTP, NAD⁺/NADH, NADP⁺/NADPH, FAD/FADH₂, FMN, coenzyme A, SAM, PAPS, glutathione, thiamine diphosphate, pyridoxal phosphate, biotin, folates, cobalamins, hemes, quinones, coenzyme M/B/F420, molybdopterin and metal ions (Mg²⁺, Mn²⁺, Zn²⁺, Ca²⁺, Co²⁺, Fe²⁺/Fe³⁺, Ni²⁺, Cu²⁺).

It does **not** contain water, O₂, CO₂, NH₃, phosphate or H⁺; use `--dynamic_cofactors` for small molecules that appear on both sides.

```
Before: C00031 + C00002 <=> C00668 + C00008     (glucose + ATP <=> glucose 6-P + ADP)
After:  C00031 <=> C00668
```

If filtering leaves a side with no molecules, the run stops ("Halting") and nothing is written for that reaction.

---

### Step 5: Convert Compound IDs to SMILES

Each compound ID is looked up in `CBRdb_C.csv`; the SMILES of each side are joined with `.`. IDs missing from `CBRdb_C.csv`, or with empty SMILES, are skipped with a warning.

---

### Step 6: Build the Canonical Index (First Run Only)

```python
df_canonical_index = get_or_build_canonical_index(df_molecules, canonical_index_file)
```

A lookup table from canonical SMILES to compound ID, used to turn the product found in Step 9 back into a compound ID. Multi-fragment SMILES get one entry per fragment. It is saved as `CBRdb_CanonicalIndex.csv` in the script folder and reused on later runs.

---

### Step 7: Select the Substrate Molecule

| Option | Selected substrate | Tie-break |
|---|---|---|
| *(default)* | Most heavy atoms | first in list |
| `--highest_CCC` | Most chiral centers (assigned or unassigned) | most heavy atoms |
| `--lowest_CCC` | Fewest chiral centers | most heavy atoms |

```
Substrates: glucose (12 heavy atoms), ATP (31 heavy atoms)
Default selection: ATP
```

---

### Step 8: Select the Atom and Map the Reaction

The atom with the highest degree (most bonds; first one if tied) is labeled with map number `1`, and the reaction **selected substrate >> all products** is sent to the mapper:

```python
def perform_atom_mapping(reaction_smiles, reaction_id):
    try:
        mapped_rxn = rxn_mapper.get_attention_guided_atom_maps([reaction_smiles])[0]['mapped_rxn']
        return mapped_rxn, "RXNMapper", None
    except Exception as e:
        if is_token_limit_error:          # e.g. "should be at most 512 tokens"
            mapped_rxn = local_mapper.get_atom_map(reaction_smiles)
            return mapped_rxn, "localmapper_fallback", None
        ...
```

Only the selected substrate is on the reactant side; the other substrates are not included in the mapping. Both mappers number the atoms themselves (see [Known Limitations](#known-limitations)).

---

### Step 9: Track the Atom Through the Products

The tracked atom's map number in the mapped reactant is determined in this order:

1. An atom with map number `1` in the reactant
2. Otherwise, the first atom in the selected substrate with the same element and degree as the selected atom
3. Otherwise, the first mapped atom of the same element in any reactant

That number is searched for in the products. The product molecule containing it is canonicalized and looked up in the canonical index:

```
tracking = "<substrate compound ID> => <product compound ID>"
```

If the number is not found in any product, the first product containing a mapped atom of the same element is used. If that also fails, the reaction goes to `Error Reactions.csv`.

**Second attempt:** if tracking fails and localmapper was used, the atom with the second-highest degree is tried.

A product whose structure is not in `CBRdb_C.csv` is reported as `Unknown`.

---

### Step 10: Write the Output

**Success**: one row appended to the output CSV (`-o`, default `AtomTracking.csv` in the script folder):

```csv
reaction_id,tracking,atom_mapped_rxn,reaction_no_stoich,reaction_after_cofactor,selection_method,mapper_used,cofactor_handling
RXN0001,C00002 => C00008,[...mapped SMILES...],C00031 + C00002 <=> C00668 + C00008,,highest heavy atom count (default),RXNMapper,none
```

**Failure**: one row in `Error Reactions.csv` (same folder as the output CSV). See [Output Results](#output-results).

---

### Step 11: Visualization (Optional)

With `--visualize`, the mapped reaction is drawn with RDKit and saved as `Reactions Visualizations/<reaction_id>.png` (300 DPI) in the output CSV's folder, with atom map numbers shown on the atoms.

---

## Key Components

### 1. RDKit (Molecular Processing)
Parses SMILES, sets and removes atom map numbers, canonicalizes structures and counts chiral centers and heavy atoms (`Chem.MolFromSmiles`, `Chem.MolToSmiles`, `atom.SetAtomMapNum`, `Chem.FindMolChiralCenters`).

### 2. RXNMapper (Primary Mapping)
A transformer (ALBERT) model trained on reaction SMILES without supervision; atom correspondences are read from its attention weights. It maps every product atom to a reactant atom. **Limit: 512 tokens** per reaction. A token is roughly one atom, bond symbol, bracket or ring-closure digit, so the limit is reached at a few hundred atoms counting all reactants and products. Large cofactors (CoA, NAD, FAD) reach it quickly.

### 3. localmapper (Fallback Mapping)
A graph neural network (built on DGL) that predicts atom mappings from local reaction templates, developed with human-in-the-loop curation. It has no token limit. In CRATS it is used **only** when RXNMapper rejects a reaction for being too long.

### 4. FileLock (Safe Parallel Writes)
Several CRATS processes can write to the same output files at once: each write takes a lock on `<output>.lock`.

### 5. Canonical Index
Pre-computed canonical SMILES for every compound fragment, so a product structure can be turned back into a compound ID with a table lookup instead of re-canonicalizing the whole compound database each time.

---

## Input Requirements

### Compound ID mode

#### 1. Reactions file (first argument; default `CBRdb_R.csv`)
| Column | Content |
|---|---|
| `id` | Reaction identifier |
| `reaction` | Equation with compound IDs, e.g. `C00031 + C00002 <=> C00668 + C00008` |

- `<=>` must separate substrates and products
- `+` separates compounds; coefficients (`2`, `n`, `m`, ...) are allowed

#### 2. `CBRdb_C.csv` (fixed file name)
| Column | Content |
|---|---|
| `compound_id` | Compound identifier used in the reactions file |
| `smiles` | Structure as RDKit-readable SMILES (may contain `.`-separated fragments) |

### SMILES mode
A CSV with a reaction SMILES column and (optionally) an ID column. See [SMILES Mode](#smiles-mode-remapping-reaction-smiles). `CBRdb_C.csv` is not needed.

### Where files are looked for
A full path is used as given. A bare file name is looked for in:
1. The current working folder
2. The script's folder
3. One folder up (`../`)
4. Two folders up (`../../`)

---

## Command-Line Options

```
python "AtomTracking(Enhanced).py" [INPUT.csv] [-o OUTPUT.csv] --row_index N [OPTIONS]
python "AtomTracking(Enhanced).py" INPUT.csv -o OUTPUT.csv --smiles [--row_index N]
```

### Input and output

| Option | Meaning |
|---|---|
| `INPUT.csv` | Reactions CSV, a name or path (default `CBRdb_R.csv`) |
| `-o`, `--output FILE` | Output CSV (default `AtomTracking.csv` in the script folder). A relative path is relative to the current folder. `Error Reactions.csv` and images go in the same folder |
| `--row_index N` | Row to process (0-based, header not counted). **Required** in compound ID mode; optional with `--smiles` (omit it to process all rows) |

### Cofactor handling (compound ID mode)

| Option | Meaning |
|---|---|
| `--static_cofactors` | Remove the 51 listed cofactors (see [Step 4](#step-4-handle-cofactors-optional)) |
| `--dynamic_cofactors` | Remove compounds present on both sides |

Both can be combined. The output column `cofactor_handling` is `none`, `static`, `dynamic` or `both`.

### Substrate selection (compound ID mode)

| Option | Meaning |
|---|---|
| *(none)* | Substrate with the most heavy atoms |
| `--highest_CCC` | Substrate with the most chiral centers (useful for following stereochemistry) |
| `--lowest_CCC` | Substrate with the fewest chiral centers |

### SMILES mode

| Option | Meaning |
|---|---|
| `--smiles` | Remap-only mode for reaction SMILES |
| `--smiles_column NAME` | Column with the reaction SMILES (default: first of `unmapped_rxn`, `unmapped_rxn_no_agents`, `reaction_smiles`, `rxn_smiles`, `smiles`, `mapped_rxns`, `reaction`) |
| `--id_column NAME` | Column with the reaction ID (default: `reaction_id`, then `id`, else the row number) |

### Visualization

| Option | Meaning |
|---|---|
| `--visualize` | Save `Reactions Visualizations/<reaction_id>.png` for each mapped reaction (both modes) |

---

## Output Results

### Compound ID mode: `OUTPUT.csv` (successful reactions)

| Column | Content |
|---|---|
| `reaction_id` | Reaction identifier |
| `tracking` | **Main result**: `<substrate ID> => <product ID>` (`Unknown` if the product is not in `CBRdb_C.csv`) |
| `atom_mapped_rxn` | Mapped reaction SMILES (selected substrate >> products) |
| `reaction_no_stoich` | Equation without coefficients |
| `reaction_after_cofactor` | Equation after cofactor removal; empty if no cofactor option was given; `No cofactor found` if nothing was removed |
| `selection_method` | How the substrate was chosen |
| `mapper_used` | `RXNMapper` or `localmapper_fallback` |
| `cofactor_handling` | `none`, `static`, `dynamic` or `both` |

Rows are appended and the file is kept sorted by `reaction_id`.

### Compound ID mode: `Error Reactions.csv` (failed reactions)

Same columns as above, plus:

| Column | Content |
|---|---|
| `error_message` | Why mapping or tracking failed |
| `reaction_smiles` | The reaction with compound IDs replaced by SMILES (filled in after each run), for inspecting failures |

`mapper_used` values for failures:

| Value | Meaning |
|---|---|
| `rxnmapper_failed_other` | RXNMapper failed for a reason other than the token limit (localmapper is not tried) |
| `rxnmapper_failed_no_fallback` | Over the token limit and localmapper is not installed |
| `both_failed` | Over the token limit and localmapper also failed |
| `RXNMapper` / `localmapper_fallback` | Mapping worked but the atom was not found in the products (`Atom tracking failed - atom not found in products`) |

### Reactions with no output row
If a reaction has no usable substrate or product SMILES (for example all of one side was removed as cofactors, or no compound ID was found in `CBRdb_C.csv`), the run prints a "Halting" message and **writes nothing** for that reaction.

### SMILES mode output
See [SMILES Mode](#smiles-mode-remapping-reaction-smiles).

---

## Batch Processing

`run_atomtracking.py` (same folder) runs compound ID mode for many rows and collects all results in one output file.

```
python run_atomtracking.py INPUT.csv -o OUTPUT.csv [--rows SPEC] [--jobs N] [-- OPTIONS]
```

| Option | Meaning |
|---|---|
| `INPUT.csv` | Reactions CSV (`id`, `reaction` columns) |
| `-o`, `--output FILE` | Output CSV (required) |
| `--rows SPEC` | `all` (default) or indices/ranges, e.g. `0-99,150,200-210` |
| `--jobs N` | Rows processed at the same time (default 1). Each job loads its own models, so 2–4 is sensible on a laptop |
| `-- OPTIONS` | Everything after `--` is passed to `AtomTracking(Enhanced).py`, e.g. `-- --static_cofactors --visualize` |

```powershell
# run from the folder holding CBRdb_C.csv
python run_atomtracking.py CBRdb_R.csv -o results.csv --rows 0-99 --jobs 4 -- --static_cofactors
```

- One progress line is printed per finished row; each row's full console output is saved to `logs/row_<index>.log` next to the output CSV.
- A row that exits with an error (missing file, reaction without `<=>`, Python error, ...) is listed at the end as **crashed**; open its log.
- Failed mapping/tracking is not a crash: those rows are in `Error Reactions.csv`. "Halting" rows count as ok but are written nowhere.
- Passing `-- --smiles` prints a warning, because SMILES mode should be run directly.

On Linux/macOS, GNU parallel works as well:
```bash
parallel -j 4 python "AtomTracking(Enhanced).py" CBRdb_R.csv -o results.csv --row_index {} --static_cofactors ::: {0..99}
```

---

## SMILES Mode (Remapping Reaction SMILES)

Use SMILES mode when your reactions are already written as reaction SMILES, for example to **remap reactions whose original atom mapping is broken** (duplicate map numbers, wrong elements, ...).

```powershell
python -W ignore "AtomTracking(Enhanced).py" reactions.csv -o remapped.csv --smiles
```

For each reaction it:
1. Removes any existing atom map numbers and a CXSMILES `|...|` suffix
2. Moves agents (`reactants>agents>products`) onto the reactant side
3. Maps the **whole reaction** (all reactants and agents) with RXNMapper, falling back to localmapper when the reaction is over 512 tokens

There is no atom selection, tracking, cofactor handling or `CBRdb_C.csv` lookup. Chirality (`@`/`@@`) and double-bond geometry are kept.

Without `--row_index`, **all rows are processed in one run** (models loaded once). `--row_index N` maps only row N. The console shows one `[PROGRESS]` line per reaction (counter, ID, mapper used and any error).

### Output columns (one row per reaction, failures included)

| Column | Content |
|---|---|
| `reaction_id` | Reaction identifier |
| `input_rxn` | Reaction as read from the input |
| `remapped_rxn` | New mapped reaction SMILES (`reactants>>products`) |
| `mapper_used` | `RXNMapper`, `localmapper_fallback`, a failure code (see above), or `not_mapped` for unreadable input |
| `product_atoms_unmapped` | Heavy product atoms left without a map number |
| `duplicate_product_maps` | Map numbers used more than once in the products |
| `product_atoms_from_agents` | Heavy product atoms mapped to a solvent/reagent (agent) atom |
| `remap_error` | Why the reaction could not be mapped (empty if it was) |

**Check `product_atoms_from_agents`.** When the reactants as written cannot supply every product atom (for example a reagent that reacted twice but is listed once), RXNMapper takes the missing atoms from solvents or reagents. The SMILES are still valid, but that part of the mapping is chemically wrong. Treat rows with a non-zero value as unreliable. The count is only possible when the input separates agents (`r>a>p`), so prefer such a column.

Re-running with the same `-o` file skips reaction IDs already in it, so an interrupted run can be restarted. The `-o` file must be new or an earlier SMILES-mode output.

---

## Error Handling

### Automatic recovery
```
RXNMapper fails because the reaction is over 512 tokens
    ↓
Try localmapper (if installed)
    ↓
If tracking then fails, try the second-most connected atom
```

### Error file post-processing (compound ID mode)
After each run, `Error Reactions.csv` gets a `reaction_smiles` column: the failed reaction with compound IDs replaced by SMILES, so failures can be inspected as structures.

### Exit codes
| Exit code | When |
|---|---|
| 0 | Reaction processed (written to the output or the error file), or "Halting" (nothing to map) |
| 1 | Input file or `CBRdb_C.csv` not found, row index out of range, reaction without `<=>`, or a Python error |

---

## Technical Details

### SMILES Notation Basics
```
Methane:       C
Ethanol:       CCO
Acetic acid:   CC(=O)O
Benzene:       c1ccccc1
D-Glucose:     OC[C@H]1OC(O)[C@H](O)[C@@H](O)[C@@H]1O
```

| Symbol | Meaning |
|---|---|
| `C`, `c` | Aliphatic, aromatic carbon |
| `()` | Branch |
| `=`, `#` | Double, triple bond |
| `[]` | Atom with explicit properties (charge, H count, map number) |
| `@`, `@@` | Tetrahedral stereo |
| `/`, `\` | Double-bond geometry |
| `.` | Separates molecules |
| `[C:5]` | Atom with map number 5 |

### Atom Mapping Example
```
Input:   CC(O)C>>CC(=O)C                              (2-propanol >> acetone)
Mapped:  [CH3:1][CH:2]([OH:3])[CH3:4]>>[CH3:1][C:2](=[O:3])[CH3:4]
```
The same number on both sides means the same atom: C2 keeps its number while its bond to O3 changes from single to double.

### Canonicalization
`CCO` and `OCC` are both ethanol; RDKit converts both to the same canonical SMILES (`CCO`), which makes structure lookup reliable.

### Chiral Centers
An atom (usually carbon) with four different substituents:
```
L-Alanine: C[C@H](N)C(=O)O
```
`@` and `@@` describe the order of the neighbors **as written in the SMILES** (anticlockwise / clockwise looking from the first neighbor). They are not the same as R/S: the CIP label depends on the substituents' priorities.

---

## Usage Examples

The reaction IDs and outputs below are illustrative.

### Example 1: Basic Atom Tracking
```powershell
python "AtomTracking(Enhanced).py" CBRdb_R.csv -o results.csv --row_index 0
```
Input row: `RXN0001, C00031 + C00002 <=> C00668 + C00008` (glucose + ATP <=> glucose 6-phosphate + ADP)

1. Looks up glucose (C00031) and ATP (C00002)
2. Selects ATP (more heavy atoms) and its most connected atom (a phosphorus)
3. Maps ATP >> products with RXNMapper
4. Finds the product containing the tracked atom, e.g. `tracking: C00002 => C00008`

### Example 2: Focusing on the Core Transformation
```powershell
python "AtomTracking(Enhanced).py" CBRdb_R.csv -o results.csv --row_index 0 --static_cofactors
```
ATP (C00002) and ADP (C00008) are on the static list, leaving `C00031 <=> C00668`:
```
tracking: C00031 => C00668
reaction_after_cofactor: C00031 <=> C00668
cofactor_handling: static
```

### Example 3: Following Stereochemistry
```powershell
python "AtomTracking(Enhanced).py" CBRdb_R.csv -o results.csv --row_index 10 --highest_CCC
```
Input row: `RXN0011, C00022 + C00010 + C00003 <=> C00024 + C00011 + C00004` (pyruvate + CoA + NAD⁺ <=> acetyl-CoA + CO₂ + NADH)

Pyruvate has no chiral centers; CoA and NAD⁺ both have several, so the one with the most chiral centers (ties broken by heavy atoms) is selected:
```
selection_method: highest chiral center count
```

### Example 4: Large Reaction with Fallback
For a reaction over RXNMapper's 512-token limit:
1. RXNMapper fails with "Reaction SMILES has ... tokens, should be at most 512"
2. CRATS switches to localmapper
3. Output: `mapper_used: localmapper_fallback`

### Example 5: Visualization
```powershell
python "AtomTracking(Enhanced).py" CBRdb_R.csv -o results.csv --row_index 25 --visualize
```
Creates `Reactions Visualizations/<reaction_id>.png` next to `results.csv`.

### Example 6: Batch Processing
```powershell
python run_atomtracking.py CBRdb_R.csv -o results.csv --rows 0-99 --jobs 4 -- --static_cofactors
```

### Example 7: Combined Cofactor Strategies
```powershell
python "AtomTracking(Enhanced).py" CBRdb_R.csv -o results.csv --row_index 50 --static_cofactors --dynamic_cofactors
```
Compounds on both sides are removed, then the static cofactors. `cofactor_handling: both`.

### Example 8: Remapping Reaction SMILES
```powershell
python -W ignore "AtomTracking(Enhanced).py" problematic_reactions.csv -o remapped.csv --smiles
```
Afterwards, filter on `remap_error` (failures) and `product_atoms_from_agents > 0` (unreliable mappings).

---

## Troubleshooting

### "CBRdb_C.csv not found in current or parent directories."
Run the command from the folder holding `CBRdb_C.csv`, or put the file in the script's folder or one/two folders above it. (Not needed with `--smiles`.)

### "... not found in current or parent directories." for the input file
Give the full path to the input CSV, or run from its folder.

### `KeyError: 'id'`, or every row crashes
The input is not a compound-ID reactions file (`id`, `reaction` columns). For reaction SMILES use `--smiles`.

### "Row index ... out of bounds."
Rows are counted from 0 and the header is not counted:
```python
import pandas as pd
print(len(pd.read_csv("CBRdb_R.csv")))   # valid indices: 0 to len-1
```

### `mapper_used: rxnmapper_failed_no_fallback`
The reaction is over 512 tokens and localmapper is not installed. See [Installation](#installation). Installing localmapper into a recent Python/PyTorch usually fails because DGL has no matching build; use the `crats` environment.

### `PyTorch was not found` / `AlbertModel requires the PyTorch library`
transformers is too new for the installed PyTorch. Install `transformers<4.47` (see `crats_environment.txt`).

### `No module named 'pkg_resources'` (localmapper)
Install `setuptools<81`.

### Many results are `NotFound` or `Unknown`
- `Unknown`: the product structure is not in `CBRdb_C.csv` (or differs in protonation/stereo from the stored SMILES)
- Not found: the tracked map number is in no product; use `--visualize` to inspect the mapping

### A "Halting" message and no output row
The reaction had no usable substrates or products after cofactor removal / compound lookup. Try without `--static_cofactors` / `--dynamic_cofactors`, and check that all compound IDs are in `CBRdb_C.csv`.

---

## Known Limitations

- **The labeled atom's number is not kept by the mappers.** CRATS labels the selected atom with map number 1 before mapping, but RXNMapper and localmapper renumber all atoms themselves, so map number 1 in the output is usually a different atom (possibly in another molecule). CRATS then identifies the tracked atom by the rules in [Step 9](#step-9-track-the-atom-through-the-products), which can pick an atom other than the one originally selected. Use `--visualize` or `atom_mapped_rxn` to check important results.
- **Only the selected substrate is mapped.** Compound ID mode maps the selected substrate against all products; other substrates are left out of the mapping, which can make the mapper assign product atoms to the wrong place.
- **Borrowed atoms in SMILES mode.** When the reactants cannot supply every product atom, RXNMapper maps product atoms to solvent/reagent atoms; see `product_atoms_from_agents`.
- **localmapper is only a fallback for size.** It is not tried when RXNMapper fails for other reasons.
- **Static cofactor list is fixed.** Edit `cofactor_ids` in the script to change it.

---

## Citation and Credits

**Core dependencies:**
- **RDKit:** Open-source cheminformatics toolkit, https://www.rdkit.org
- **RXNMapper:** Schwaller, P., et al. (2021). "Extraction of organic chemistry grammar from unsupervised learning of chemical reactions." *Science Advances* 7, eabe4166.
- **localmapper:** Chen, S., et al. (2024). "Precise atom-to-atom mapping for organic reactions via human-in-the-loop machine learning." *Nature Communications* 15, 2250.
- **DGL:** Deep Graph Library, https://www.dgl.ai

## How to Cite

M. Reza Shahjahan, CRATS_Atom_Tracking, GitHub, 2025, https://github.com/AstroBioReza/Atom_Tracking
