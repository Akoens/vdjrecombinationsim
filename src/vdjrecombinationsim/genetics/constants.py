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
