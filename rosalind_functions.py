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

