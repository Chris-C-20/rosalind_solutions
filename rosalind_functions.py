#DNA
def count_nucleotides(dna):
    a = dna.count("A")
    c = dna.count("C")
    g = dna.count("G")
    t = dna.count("T")
    return str(a) + " " + str(c) + " " + str(g) + " " + str(t)

#RNA
def transcribe_dna_to_rna(dna):
    rna = dna.replace("T", "U")
    return rna

#REVC
def reverse_complement(dna):
    complement = {"A": "T", "T": "A", "C": "G", "G": "C"}
    reverse_comp = ""
    for nuc in reversed(dna):
        reverse_comp = reverse_comp + complement[nuc]
    return reverse_comp

#GC
def gc_content(fasta):
    best_id, best_gc = None, -1.0
    for rec in fasta.strip().split(">")[1:]:
        lines = rec.strip().split("\n")
        seq = "".join(lines[1:])
        gc = 100 * (seq.count("G") + seq.count("C")) / len(seq)
        if gc > best_gc:
            best_id, best_gc = lines[0].strip(), gc
    return best_id, best_gc

#HAMM
def hamming_distance(s, t):
    return sum(1 for a, b in zip(s, t) if a != b)

#PROT
def translate_rna(rna):  
    bases = "UCAG"
    aas = "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"
    table = {}
    i = 0
    for a in bases:
        for b in bases:
            for c in bases:
                table[a + b + c] = aas[i]
                i += 1
    protein = ""
    for k in range(0, len(rna) - 2, 3):
        aa = table[rna[k:k + 3]]
        if aa == "*":
            break
        protein += aa
    return protein

#SUBS
def find_motif(s, t):
    positions = []
    for i in range(len(s) - len(t) + 1):
        if s[i:i + len(t)] == t:
            positions.append(i + 1)
    return " ".join(str(p) for p in positions)

#PRTM
def protein_mass(p):  # PRTM
    mass = {"A": 71.03711, "C": 103.00919, "D": 115.02694, "E": 129.04259,
            "F": 147.06841, "G": 57.02146, "H": 137.05891, "I": 113.08406,
            "K": 128.09496, "L": 113.08406, "M": 131.04049, "N": 114.04293,
            "P": 97.05276, "Q": 128.05858, "R": 156.10111, "S": 87.03203,
            "T": 101.04768, "V": 99.06841, "W": 186.07931, "Y": 163.06333}
    return round(sum(mass[a] for a in p), 3)

#REVP
def reverse_palindromes(fasta):
    dna = ""
    for line in fasta.strip().split("\n"):
        if not line.startswith(">"):
            dna = dna + line.strip()

    pairs = {"A": "T", "T": "A", "C": "G", "G": "C"}
    answers = []

    for start in range(len(dna)):
        for length in range(4, 13):
            if start + length > len(dna):
                break
            segment = dna[start:start + length]

            reverse_comp = ""
            for base in segment:
                reverse_comp = pairs[base] + reverse_comp

            if segment == reverse_comp:
                answers.append((start + 1, length))

    return answers

#TRAN
def ts_tv_ratio(s1, s2):
    purines = "AG"
    pyrimidines = "CT"
    transitions = 0
    transversions = 0

    for i in range(len(s1)):
        a = s1[i]
        b = s2[i]
        if a != b:
            if a in purines and b in purines:
                transitions = transitions + 1
            elif a in pyrimidines and b in pyrimidines:
                transitions = transitions + 1
            else:
                transversions = transversions + 1

    return transitions / transversions