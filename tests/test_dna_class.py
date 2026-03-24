from biokit import Dna

raw_seq = Dna.generate_seq(20)
raw_seq2 = Dna.generate_seq(25)
my_dna = Dna(raw_seq)
my_dna2 = Dna(raw_seq2)
mers = my_dna.kmer_generator(5)
codons = my_dna.orf_generator("t")
my_dna.align_global(my_dna2, match=2, mismatch=-1, gap=-2)
print(my_dna.format_alignment())

my_dna = Dna("TACGTTACCCCTTTACAATGGTCCAGGCTTGAATAACTCCATTCTGTAAATT")
len(my_dna)
my_dna.translate("t", result="best")
my_dna.orf_generator("t").orf3 # type: ignore # 
