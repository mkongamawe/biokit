# Welcome to **biokit**
This repo aims to automate basic bioinformatics workflows

# Installing
1. clone the repository
```{bash}
git clone
```
2. At the root of the directory run <To update this section>
```{bash}
pip install -e .
```
# Usage
In python you can use the function as follows
```{python}
from biokit import Dna

# Generate a random sequence
raw_seq = Dna.generate_seq(100)

# Convert the sequence to a Dna object
seq1 = Dna(raw_seq)
print(seq1)
```