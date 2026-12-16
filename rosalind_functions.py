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