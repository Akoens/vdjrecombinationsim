# One-letter amino acid code -> full name (shown in the visual panel's hover help).
AMINO_ACIDS = {
    "A": "Alanine",
    "R": "Arginine",
    "N": "Asparagine",
    "D": "Aspartic acid",
    "C": "Cysteine",
    "E": "Glutamic acid",
    "Q": "Glutamine",
    "G": "Glycine",
    "H": "Histidine",
    "I": "Isoleucine",
    "L": "Leucine",
    "K": "Lysine",
    "M": "Methionine",
    "F": "Phenylalanine",
    "P": "Proline",
    "S": "Serine",
    "T": "Threonine",
    "W": "Tryptophan",
    "Y": "Tyrosine",
    "V": "Valine",
    "*": "Stop"  # Stop codon
}


NUCLEOTIDES = {"A", "T", "C", "G"}
COMPLEMENT_NUCLEOTIDES = {"A": "T", "T": "A", "C": "G", "G": "C"}

# Standard genetic code; "*" marks a stop codon.
CODON_TO_AMINO_ACIDS = {
    "TTT": "F", "TTC": "F",  # Phenylalanine
    "TTA": "L", "TTG": "L",  # Leucine
    "CTT": "L", "CTC": "L", "CTA": "L", "CTG": "L",  # Leucine
    "ATT": "I", "ATC": "I", "ATA": "I",  # Isoleucine
    "ATG": "M",  # Methionine (Start codon)
    "GTT": "V", "GTC": "V", "GTA": "V", "GTG": "V",  # Valine
    "TCT": "S", "TCC": "S", "TCA": "S", "TCG": "S",  # Serine
    "CCT": "P", "CCC": "P", "CCA": "P", "CCG": "P",  # Proline
    "ACT": "T", "ACC": "T", "ACA": "T", "ACG": "T",  # Threonine
    "GCT": "A", "GCC": "A", "GCA": "A", "GCG": "A",  # Alanine
    "TAT": "Y", "TAC": "Y",  # Tyrosine
    "TAA": "*", "TAG": "*", "TGA": "*",  # Stop codons
    "CAT": "H", "CAC": "H",  # Histidine
    "CAA": "Q", "CAG": "Q",  # Glutamine
    "AAT": "N", "AAC": "N",  # Asparagine
    "AAA": "K", "AAG": "K",  # Lysine
    "GAT": "D", "GAC": "D",  # Aspartic acid
    "GAA": "E", "GAG": "E",  # Glutamic acid
    "TGT": "C", "TGC": "C",  # Cysteine
    "TGG": "W",  # Tryptophan
    "CGT": "R", "CGC": "R", "CGA": "R", "CGG": "R",  # Arginine
    "AGT": "S", "AGC": "S",  # Serine
    "AGA": "R", "AGG": "R",  # Arginine
    "GGT": "G", "GGC": "G", "GGA": "G", "GGG": "G"  # Glycine
}

# Recombination signal sequence (RSS) consensus, written as the 3' RSS of a coding
# segment: heptamer, 12 or 23 bp spacer, nonamer. A 5' RSS is its reverse complement.
HEPTAMER = "CACAGTG"
NONAMER = "ACAAAAACC"
SPACERS = (12, 23)

# Start of the heavy-chain constant region DNA, and the amino acids it must translate to.
CONSTANT_START = "CCTCCACCAAGG"
CONSTANT_AA = (
    "STKGPSVFPLAPSSKSTSGGTAALGCLVKDYFPEPVTVSWNSGALTSGVHTFPAVLQSSGLYSLSSVVTVPSSSLGTQTYIC"
    "NVNHKPSNTKVDKKVGERPAQGGRVSAGSQAQRSCLDASRLCSPSPGQQGRPRLPLHPEASARPTHAQGEG"
)
