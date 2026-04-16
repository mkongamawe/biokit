from biokit import Rna

my_rna = Rna("AUGGCAAAGCCAU")
hairpins = my_rna.find_hairpins(min_length=3)