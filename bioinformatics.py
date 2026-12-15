sequence1 = 'AGCTTTTCATTCTGACTGCAACGGGCAATATGTCTCTGTGTGGATTAAAAAAAGAGTGTCTGATAGCAGC'
def dna_to_rna(dna):
  rna = dna.replace("T", "U")
  return rna

dna_to_rna(sequence1)