# NephVar Phosphoproteome

**NephVar Precision Medicine Initiative**

An integrated research resource for human podocyte proteomics, human reference phosphorylation, mouse experimental proteomics, kinase predictions, protein turnover and clinical missense variation associated with early-onset kidney disease.

- **Website:** [nephvar.github.io/phosphoproteome](https://nephvar.github.io/phosphoproteome/)
- **Companion resource:** [NephVar Dictionary](https://nephvar.github.io/dictionary/)

## Database overview

Initial release (December 2026):

| Dataset | Count |
| --- | ---: |
| Searchable gene profiles | 7,091 |
| Human protein accessions in searchable profiles | 9,238 |
| Human reference phosphosites (complete compiled table) | 116,982 |
| Human experimental phosphosites in searchable profiles | 96,263 |
| Mouse phosphosites (complete compiled table) | 16,966 |
| Accepted human–mouse site correspondences | 6,644 |
| Clinical missense records | 50,339 |
| Unique ClinVar variants with sequence-supported site associations | 2,949 |
| Variant–phosphosite associations | 5,402 |
| Downloadable datasets | 66 |

## Programmatic access

The database is hosted as static JSON files on GitHub. Each gene has an independently accessible profile, so individual proteins can be investigated without downloading the entire database or rerunning the original proteomic analysis. No API key is needed for public data access.

```text
https://raw.githubusercontent.com/NephVar/phosphoproteome/main/data/genes/GENE.json
```

For example: [INF2.json](https://raw.githubusercontent.com/NephVar/phosphoproteome/main/data/genes/INF2.json), [NPHS2.json](https://raw.githubusercontent.com/NephVar/phosphoproteome/main/data/genes/NPHS2.json), and [NHERF1.json](https://raw.githubusercontent.com/NephVar/phosphoproteome/main/data/genes/NHERF1.json).

### 1. Python setup

Run this cell once in Google Colab or Jupyter. Subsequent examples use these helper functions. Install `requests` and `pandas` if they are not already available.

```python
import requests
import pandas as pd
from functools import lru_cache
from urllib.parse import quote
from IPython.display import display

REF = "main"  # Use a commit SHA instead to reproduce a specific release.
BASE = f"https://raw.githubusercontent.com/NephVar/phosphoproteome/{REF}"
ALIASES = {
    "SLC9A3R1": "NHERF1",
    "MTTL1": "MT-TL1",
    "ADCK4": "COQ8B",
    "KAL1": "ANOS1",
}

@lru_cache(maxsize=16)
def get_gene(gene):
    gene = ALIASES.get(gene.strip().upper(), gene.strip().upper())
    response = requests.get(
        f"{BASE}/data/genes/{quote(gene, safe='')}.json", timeout=90
    )
    response.raise_for_status()
    return response.json()

def table(data, name):
    return pd.DataFrame(data.get(name, []))

def select(df, **filters):
    if df.empty:
        return df.copy()
    mask = pd.Series(True, index=df.index)
    for column, value in filters.items():
        if column not in df.columns:
            raise KeyError(f"Column not found: {column}")
        mask &= df[column].eq(value).fillna(False)
    return df.loc[mask].copy()
```

### 2. Retrieve all information for a specific gene

Example: retrieve all available information for INF2.

```python
data = get_gene("INF2")
display(pd.Series(data["summary"]))

for name, rows in data.items():
    if isinstance(rows, list) and rows:
        print(f"\n{name}: {len(rows):,} records")
        display(pd.DataFrame(rows).head(10))
```

Replace `INF2` with any searchable gene, such as `ACTN4`, `TRPC6`, `NPHS1`, `NPHS2`, `PKD2` or `NHERF1`. Each table is retained in `data`; the display is limited to ten rows for convenience.

### 3. Retrieve all phosphorylation sites for a protein

Example: inspect the accession-specific phosphorylation inventory of human inverted formin 2 (Q27J81).

```python
data = get_gene("INF2")
sites = select(table(data, "human_sites"), uniprot="Q27J81")

if not sites.empty:
    display(sites.sort_values("position")[
        ["site_id", "residue", "position", "motif", "Eul", "Ochoa",
         "NEJM", "Human_experimental_evidence", "Mouse_projection_only"]
    ])
```

`Eul` and `Ochoa` indicate human evidence from the integrated sources. `NEJM` indicates accepted correspondence with a mouse experimental phosphorylation site. `Mouse_projection_only` identifies candidate human sites without direct human evidence in the integrated datasets.

### 4. Investigate a specific phosphorylation site

Example: human podocin S277 (Q9NP85), a mouse-projected candidate site in the initial release.

```python
GENE = "NPHS2"
ACCESSION = "Q9NP85"
POSITION = 277
RESIDUE = "S"

data = get_gene(GENE)

queries = {
    "Human site inventory": (
        "human_sites", dict(uniprot=ACCESSION, position=POSITION, residue=RESIDUE)
    ),
    "Kinase predictions": (
        "kinase_predictions", dict(uniprot=ACCESSION, position=POSITION, residue=RESIDUE)
    ),
    "Human–mouse correspondence": (
        "conserved_sites", dict(human_accession=ACCESSION,
                                human_position=POSITION, human_residue=RESIDUE)
    ),
    "Clinical variant associations": (
        "associations", dict(uniprot=ACCESSION, phosphosite_position=POSITION)
    ),
}

for label, (name, filters) in queries.items():
    result = select(table(data, name), **filters)
    print(f"\n{label}: {len(result)} records")
    display(result) if not result.empty else print("No matching records in this dataset.")
```

Change `GENE`, `ACCESSION`, `POSITION` and `RESIDUE` to investigate a different site. Use the protein accession to avoid conflating different isoform coordinates. S277 is a candidate human site supported by mouse evidence, not a direct observation of human phosphorylation.

### 5. Examine kinase predictions and phosphosite functional annotations

Example: retrieve all available kinase prediction records for human INF2.

```python
data = get_gene("INF2")
kinases = select(table(data, "kinase_predictions"), uniprot="Q27J81")
display(kinases)
```

To examine only a selected site, filter by `position` (and optionally `residue`). Prediction scores are computational evidence and do not establish kinase–substrate interactions experimentally.

### 6. Identify clinically classified variants near phosphorylation sites

Example: find pathogenic or likely pathogenic variants within seven residues of phosphorylation sites in human podocin.

```python
data = get_gene("NPHS2")
a = select(table(data, "associations"), uniprot="Q9NP85", classification="P/LP")

if not a.empty:
    display(a.sort_values("absolute_distance")[[
        "VariationID", "variant", "original_classification", "phosphosite",
        "distance", "association_type", "WT_motif", "Mutant_motif",
        "mapping_status", "evidence_sources", "Mouse_projection_only"
    ]])
```

For a gene with more associations, such as INF2 or ACTN4, change the gene and accession accordingly. For direct substitutions only, filter the full association table by `distance == 0`. Positive and negative distances indicate downstream and upstream residues, respectively. Classifications reflect the original ClinVar snapshot and are not new clinical interpretations.

To retrieve all clinical variants, including those without phosphorylation associations:

```python
variants = table(get_gene("NPHS2"), "clinical_variants")
display(variants)
```

### 7. Retrieve native mouse phosphorylation evidence

Example: inspect verified mouse nephrin phosphorylation sites, even if no corresponding human site was accepted by the cross-species mapping pipeline.

```python
data = get_gene("NPHS1")
mouse = table(data, "mouse_sites")

if not mouse.empty:
    verified = mouse.loc[mouse["Cross_species_eligible"].eq(True)]
    display(verified.sort_values("position"))
```

In the initial release, NPHS1 has seven verified mouse phosphorylation sites but no accepted human residue projection. Mouse coordinates must not be interpreted as human coordinates.

### 8. Examine protein expression, phosphorylation dynamics and turnover

Example: retrieve temporal and differential phosphorylation, protein expression and half-life measurements for ACTN4.

```python
data = get_gene("ACTN4")

for name in [
    "protein_temporal", "phosphosite_temporal",
    "protein_differential", "phosphosite_differential",
    "faseb_expression", "faseb_half_life",
    "mouse_protein_differential", "mouse_sites"
]:
    df = table(data, name)
    if not df.empty:
        print(f"\n{name}: {len(df)} records")
        display(df)
```

The human podocyte temporal experiments include WT and control conditions at available time points. Mouse differential data reflect nephrin-immunization versus control. Measurements and statistical comparisons remain source-specific.

### 9. Retrieve complete tables for cohort-level analyses

Individual gene profiles cover the searchable gene population, not every phosphoprotein in the human reference atlas. For analyses spanning the entire reference dataset, use the downloadable tables instead.

```python
# Complete compiled human phosphorylation inventory
url = f"{BASE}/downloads/human_phosphosite_master.csv.gz"
master = pd.read_csv(url, compression="gzip", low_memory=False)

display(master.head())
print(f"{len(master):,} records")

# All sequence-supported clinical variant–phosphosite associations
url = f"{BASE}/downloads/supported_variant_phosphosite_associations.csv.gz"
associations = pd.read_csv(url, compression="gzip", dtype={"VariationID": str})
display(associations.groupby("gene")["VariationID"].nunique().sort_values(ascending=False))
```

The [download catalog](https://raw.githubusercontent.com/NephVar/phosphoproteome/main/data/downloads.json) lists available filenames and any split archive parts. For split downloads, concatenate the numbered parts in order before decompressing.

## Gene profile schema

| JSON key | Content |
| --- | --- |
| `summary` | Gene identifiers, aliases and evidence counts |
| `proteins` | Human accession-specific reference sequences |
| `human_sites` | Human experimental sites and accepted mouse projections |
| `human_source_evidence` | Source-level human site records |
| `kinase_predictions` | Ochoa-linked functional scores and kinase predictions as available |
| `protein_temporal`, `phosphosite_temporal` | Eul temporal measurements |
| `protein_differential`, `phosphosite_differential` | Eul statistical comparisons |
| `eul_protein_measurements`, `eul_phosphosite_measurements` | Original Eul measurement records |
| `faseb_expression`, `faseb_half_life` | Human podocyte expression and turnover |
| `mouse_sites`, `mouse_protein_differential` | Native mouse phosphorylation and protein statistics |
| `conserved_sites`, `orthology` | Human–mouse residue correspondence and gene orthology |
| `clinical_variants` | Original clinical missense records and parsing annotations |
| `variant_mappings`, `variant_mapping_audit` | Sequence-specific variant mapping and audit results |
| `associations` | Sequence-supported direct and flanking variant–site associations |

An empty table means no records are available for that gene in the corresponding integrated source. It does not establish biological absence.

## Reproducibility

The examples use the current `main` branch by default. For a manuscript or other reproducible analysis, set `REF` in the setup cell to the exact commit SHA used in the analysis. The initial database deployment commit was `1a41a24fe7c3656f3e7f0637dfc3203a60539061`. Source manifests and mapping audits are available in the downloads directory. Record the accession, residue coordinate, evidence source, and database commit in downstream analyses.

## Sources and interpretation

The database integrates Eul human podocyte proteomics; the Ochoa human reference phosphoproteome and associated kinase predictions; FASEB human podocyte expression and protein turnover; NEJM mouse nephrin-immunization proteomics; UniProt reference proteomes; Ensembl Compara orthology; NCBI RefSeq; and the NephVar ClinVar snapshot. Cite the relevant original studies and database releases when using their data.

Human experimental phosphorylation, native mouse phosphorylation and projected human sites represent distinct evidence types. Cross-species coverage is limited by available experimental records, orthology and alignment quality. Ten large protein alignments were deferred in the initial analysis. Variant–site proximity is hypothesis-generating and does not establish pathogenicity or a demonstrated effect on phosphorylation. Sequence-supported mappings are distinguished from tentative or unresolved mappings. MT-TL1 is a mitochondrial tRNA gene and does not encode a protein.

**For research use only.** Review upstream data licenses and attribution requirements before redistributing data.
