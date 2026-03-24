import random
from typing import TYPE_CHECKING

if TYPE_CHECKING:
    from biokit.dna import Dna


class Protein:
    """
    A class for protein sequence analysis.

    :param sequence: The protein sequence
    :type sequence: str

    :Example:

        >>> from biokit import Protein
        >>> prot = Protein("MTSWKLITNRQEGGHVY*")
        >>> print(prot)
        Protein Sequence: MTSWKLITNRQEGGHVY*
        >>> prot.analyse_protein()
        'The molecular weight is 1.98 kDa'
    """

    # Codon table
    CODON_TABLE = {
        'TTT': 'F', 'TTC': 'F', 'TTA': 'L', 'TTG': 'L',
        'TCT': 'S', 'TCC': 'S', 'TCA': 'S', 'TCG': 'S',
        'TAT': 'Y', 'TAC': 'Y', 'TAA': '*', 'TAG': '*',
        'TGT': 'C', 'TGC': 'C', 'TGA': '*', 'TGG': 'W',
        'CTT': 'L', 'CTC': 'L', 'CTA': 'L', 'CTG': 'L',
        'CCT': 'P', 'CCC': 'P', 'CCA': 'P', 'CCG': 'P',
        'CAT': 'H', 'CAC': 'H', 'CAA': 'Q', 'CAG': 'Q',
        'CGT': 'R', 'CGC': 'R', 'CGA': 'R', 'CGG': 'R',
        'ATT': 'I', 'ATC': 'I', 'ATA': 'I', 'ATG': 'M',
        'ACT': 'T', 'ACC': 'T', 'ACA': 'T', 'ACG': 'T',
        'AAT': 'N', 'AAC': 'N', 'AAA': 'K', 'AAG': 'K',
        'AGT': 'S', 'AGC': 'S', 'AGA': 'R', 'AGG': 'R',
        'GTT': 'V', 'GTC': 'V', 'GTA': 'V', 'GTG': 'V',
        'GCT': 'A', 'GCC': 'A', 'GCA': 'A', 'GCG': 'A',
        'GAT': 'D', 'GAC': 'D', 'GAA': 'E', 'GAG': 'E',
        'GGT': 'G', 'GGC': 'G', 'GGA': 'G', 'GGG': 'G'
    }

    # Amino acids properties are given weights
    AA_PROPERTIES = {
        'A': {'hydrophobicity': 2, 'charge': 0, 'polarity': 1},
        'R': {'hydrophobicity': 0, 'charge': 2, 'polarity': 2},
        'N': {'hydrophobicity': 0, 'charge': 1, 'polarity': 2},
        'D': {'hydrophobicity': 0, 'charge': 2, 'polarity': 2},
        'C': {'hydrophobicity': 2, 'charge': 0, 'polarity': 1},
        'Q': {'hydrophobicity': 0, 'charge': 1, 'polarity': 2},
        'E': {'hydrophobicity': 0, 'charge': 2, 'polarity': 2},
        'G': {'hydrophobicity': 1, 'charge': 0, 'polarity': 1},
        'H': {'hydrophobicity': 1, 'charge': 1, 'polarity': 2},
        'I': {'hydrophobicity': 3, 'charge': 0, 'polarity': 0},
        'L': {'hydrophobicity': 3, 'charge': 0, 'polarity': 0},
        'K': {'hydrophobicity': 0, 'charge': 2, 'polarity': 2},
        'M': {'hydrophobicity': 0, 'charge': 0, 'polarity': 0},
        'F': {'hydrophobicity': 3, 'charge': 0, 'polarity': 0},
        'P': {'hydrophobicity': 1, 'charge': 0, 'polarity': 1},
        'S': {'hydrophobicity': 1, 'charge': 0, 'polarity': 2},
        'T': {'hydrophobicity': 1, 'charge': 0, 'polarity': 2},
        'W': {'hydrophobicity': 3, 'charge': 0, 'polarity': 1},
        'Y': {'hydrophobicity': 2, 'charge': 0, 'polarity': 2},
        'V': {'hydrophobicity': 3, 'charge': 0, 'polarity': 0},
        '*': {'hydrophobicity': 0, 'charge': 0, 'polarity': 0}
    }

    def __init__(self, sequence):
        self.sequence = sequence.upper()

    @classmethod
    def from_dna(cls, dna_obj):
        """ This creates a protein instance directly from a Dna object"""
        if type(dna_obj).__name__ != 'Dna':
            raise TypeError("Must provide a Dna object")
        
        # Get the translated sequence from the DNA object
        translation_data = dna_obj.translate("c", result="best")
        protein_seq = getattr(translation_data, 'protein') #, translation_data.get('protein'))
        return cls(protein_seq)

    def __repr__(self):
        return f"Protein Sequence: {self.sequence}"
    
    @staticmethod
    def generate_protein(n:int):
        """
        This function generates a random protein sequence of length n.
        
        :param n: The length of the protein sequence to generate
        :type n: int
        """
        if not isinstance(n, int) or n <= 0:
            raise TypeError("n must be a positive integer")
        
        def compute_weight(aa_prop):
            # These coefficients are adjustable
            return (
                2 * aa_prop['hydrophobicity'] # Here hydrophobicity is favoured
                + 1 * aa_prop['polarity'] # Polarity has moderate effect
                - 1 * aa_prop['charge'] # penalize charge
            )
        
        items = list(Protein.CODON_TABLE.items())
        codons = [codon for codon, aa in items]
        aas = [aa for codon, aa in items]

        weights = [
            compute_weight(Protein.AA_PROPERTIES[aa])
            for aa in aas
        ]

        # Ensure no negative weights
        weights = [max(0, w) for w in weights]

        # Choose amino acids (not codons) weighted by properties
        chosen_aas = random.choices(aas, weights=weights, k=n-2)

        # Join with start M and stop *
        return "M" + "".join(chosen_aas) + "*"
    
    def to_dna(self):
        """
        Reverse-translates protein to DNA by picking a valid codon for each AA.
        """
        # Create a mapping of AA to all its possible codons
        aa_to_codons = {}
        for codon, aa in self.CODON_TABLE.items():
            if aa not in aa_to_codons:
                aa_to_codons[aa] = []
            aa_to_codons[aa].append(codon)
            
        dna_seq = []
        for aa in self.sequence:
            # Look up all codons for this AA
            possible_codons = aa_to_codons.get(aa, ["NNN"]) 
            # Randomly pick one of the valid codons
            dna_seq.append(random.choice(possible_codons))
            
        return "".join(dna_seq)
    
    def analyse_protein(self):
        """
        This function analyses the protein by calculating the molecular weight of the protein.
        """

        mol_weight = (len(self.sequence) * 110)/1000
        return f"The molecular weight is {mol_weight} kDa" 
                
