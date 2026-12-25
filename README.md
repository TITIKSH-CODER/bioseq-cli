# BioSeq-CLI: DNA Sequence Analyzer

A lightweight, command-line bioinformatics tool built with Python and Biopython for analyzing nucleotide sequences both **online (live from NCBI)** and **offline (local FASTA/GenBank files)**.

## Features
- **Live NCBI Fetching:** Fetch nucleotide sequences directly via Accession ID using `Bio.Entrez` (supports both GenBank and FASTA formats).
- **Offline File Analysis:** Parse single or multi-record local `.fasta`, `.gb`, and `.gbk` files using `Bio.SeqIO`.
- **Sequence Statistics:** Calculates sequence length, nucleotide counts (`A`, `T`, `G`, `C`), GC content (`%`), and Melting Temperature (`Tm` in °C).
- **Custom 3-Frame ORF Finder:** Scans all three forward reading frames (`0`, `1`, `2`) for `ATG`-initiated Open Reading Frames and identifies the longest translated protein.
- **GenBank Feature Extraction:** Displays organism metadata, molecule type, and key `gene` and `CDS` annotations.
- **Local Caching (`--save`):** Optionally save fetched NCBI records locally for offline reuse.

## Installation

1. Clone the repository:
   ```bash
   git clone https://github.com/TITIKSH-CODER/bioseq-cli.git
   cd bioseq-cli
   ```
2. Install dependencies:
   ```bash
   pip install -r requirements.txt
   ```
3. Open `analyser.py` and update `Entrez.email` with your email address (required by NCBI Entrez).

## Usage

```bash
# View all available options
python analyser.py -h

# Fetch and analyze a sequence live from NCBI (default: GenBank format)
python analyser.py --ncbi NM_000207

# Fetch in FASTA format
python analyser.py --ncbi NM_000207 --format fasta

# Fetch from NCBI and save a local copy for offline use
python analyser.py --ncbi NM_000207 --save

# Analyze a local GenBank or FASTA file offline
python analyser.py --file NM_000207.gb
```

### Example Accession IDs to Try
- `NM_000207` — Human Insulin (*INS*)
- `NM_000518` — Human Hemoglobin Beta (*HBB*)
- `NM_000546` — Human Tumor Protein p53 (*TP53*)
- `NC_045512` — SARS-CoV-2 Complete Genome

## Roadmap (v2.0)
- [ ] Reverse-complement scanning for full 6-frame ORF detection
- [ ] Offline Pairwise Sequence Alignment (`--align`)
- [ ] Automated `.txt` / `.csv` report export

## Tech Stack
- Python 3
- Biopython (`Seq`, `SeqIO`, `Entrez`, `SeqUtils`)
- `argparse` (Standard Library CLI)