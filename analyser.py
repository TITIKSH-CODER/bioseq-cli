import argparse
from io import StringIO
from Bio import Entrez,SeqIO
from Bio.SeqUtils import gc_fraction, MeltingTemp as mt
Entrez.email = "your_email@gmail.com"
def find_orfs_3frame(dna):
    '''Scans all 3 forward reading frame for ATG-intiated ORFs'''
    dna_upper=dna.upper()
    orfs=[]

    for frame in range(3):
        Sequence=dna_upper[frame:]
        for i in range(0,len(Sequence)-2,3):
            codon=str(Sequence[i:i+3])
            if codon == 'ATG':
              orf_seq = Sequence[i:]
              trimmed=orf_seq[:len(orf_seq)-(len(orf_seq)%3)]
              protein=trimmed.translate(to_stop=True)
              orfs.append((len(protein),frame,frame+i,str(protein)))

    return orfs

def analyze_record(record):
    dna=record.seq.upper()
    count={base:dna.count(base) for base in 'ATGC'}
    orfs=find_orfs_3frame(dna)
    lines = [
        "=" * 55,
        f"ID            : {record.id}",
        f"Description   : {record.description}",
        f"Organism      : {record.annotations.get('organism', 'N/A (FASTA MODE)')}",
        f"Molecule Type : {record.annotations.get('molecule_type', 'N/A')}",
        f"Length        : {len(dna)} bp",
        f"Base Counts   : A={count['A']}  T={count['T']}  G={count['G']}  C={count['C']}",
        f"GC Content    : {round(gc_fraction(dna) * 100, 2)} %",
        f"Melting Tm    : {round(mt.Tm_GC(dna, strict=False), 2)} °C",
        f"First 30 bp   : {dna[:30]}",
    ]
     # 1. Longest ORF dhundhna (Bina lambda ke, simple for loop!)
    if orfs:
        longest = orfs[0]
        for item in orfs:
            if item[0] > longest[0]:       # item[0] mein protein ki length hai
                longest = item

        length_aa, frame, pos, protein = longest
        lines.append(f"3-Frame ORFs  : {len(orfs)} start codons found")
        lines.append(f"Longest ORF   : Frame {frame} | Pos {pos} | {length_aa} aa | {protein[:40]}")
    else:
        lines.append("3-Frame ORFs  : None found")

    # 2. GenBank Features
    if record.features:
        lines.append(f"\nKey Features (Total: {len(record.features)}):")
        for f in record.features:
            if f.type in ["gene", "CDS"]:
                product = f.qualifiers.get("product", [""])[0]
                lines.append(f"  - {f.type} | Location: {f.location} | {product}")

    lines.append("=" * 55)

    # 3. Saari lines print kar do
    for line in lines:
        print(line)


# 4. Terminal One-Liner Setup (argparse)
parser = argparse.ArgumentParser(description="BioSeq-CLI: DNA Sequence Analyzer")
parser.add_argument("--ncbi", help="NCBI Accession ID (e.g. NM_000207)")
parser.add_argument("--file", help="Local .fasta or .gb file")
parser.add_argument("--format", choices=["fasta", "genbank"], default="genbank")
parser.add_argument("--save", action="store_true", help="Save NCBI file locally")

args = parser.parse_args()

# Mode 1: Direct Online NCBI Fetch
if args.ncbi:
    if args.format == "genbank":
        rettype = "gb"
    else:
        rettype = "fasta"

    print("Fetching", args.ncbi, "from NCBI...")
    handle = Entrez.efetch(db="nucleotide", id=args.ncbi, rettype=rettype, retmode="text")
    raw_data = handle.read()
    handle.close()

    if args.save:
        filename = args.ncbi + "." + rettype
        with open(filename, "w") as out:
            out.write(raw_data)
        print("Saved local copy:", filename)

    record = SeqIO.read(StringIO(raw_data), args.format)
    analyze_record(record)

# Mode 2: Offline Local File
elif args.file:
    if args.file.endswith(".gb") or args.file.endswith(".gbk"):
        fmt = "genbank"
    else:
        fmt = "fasta"

    for record in SeqIO.parse(args.file, fmt):
        analyze_record(record)

else:
    parser.print_help()