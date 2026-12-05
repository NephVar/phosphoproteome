# NephVar Phosphoproteome

NephVar Precision Medicine Initiative

## Overview

An integrated research resource for human podocyte
and mouse experimental proteomics, phosphorylation,
kinase predictions, protein turnover and clinical
variation associated with early-onset kidney disease.

## Data sources

- Eul human podocyte proteome and phosphoproteome
- Ochoa human reference phosphoproteome
- Sequence-based kinase predictions
- FASEB human podocyte expression and protein turnover
- NEJM mouse nephrin-immunization proteomics
- UniProt human and mouse reference proteomes
- Ensembl Compara gene orthology
- Version-specific NCBI RefSeq sequences
- NephVar ClinVar snapshot

## Scientific interpretation

Human experimental phosphorylation and mouse-only
human residue projections are distinct evidence types.

Native mouse phosphorylation remains available even
when no reliable corresponding human residue is found.

Variant-phosphosite proximity is hypothesis-generating
and does not demonstrate altered phosphorylation
or establish clinical pathogenicity.

Clinical classifications are retained from the
original NephVar source snapshot.

The searchable gene population comprises the Eul
protein gene inventory and additional NephVar genes.
The full human reference phosphoproteome is also
available through the downloadable source tables.

Mapping uncertainties, unresolved transcripts,
ambiguous alignments and classification conflicts
are preserved in the downloadable audit files.

Ten exceptionally large protein alignments were
deferred during the cross-species analysis.

MT-TL1 is a non-protein-coding mitochondrial tRNA gene.

## Local preview

From this directory, run:

    python -m http.server 8000

Then open http://localhost:8000.

Opening index.html directly from the filesystem may
prevent JSON loading because of browser restrictions.

## GitHub Pages

Upload the contents of this archive to the
phosphoproteome/ directory of the NephVar website.

## Redistribution

Review upstream dataset licenses, redistribution
permissions, source citations and attribution
requirements before public deployment.

For research use only.
