import random
from .dna import Dna

class Rna:
    """
    This class represents an RNA sequence
    """
    def __init__(self, sequence: str):
        allowed_bases = set("ACGU")
        if not all(base in allowed_bases for base in sequence.upper()):
            raise ValueError("Invalid RNA sequence: only A, C, G, U are allowed")
        self.sequence = sequence.upper()

    def __repr__(self):
        "What is returned when we: >>> my_rna"
        return f"RNA(sequence='{self.sequence}')"
    
    def __str__(self):
        "What is returned when we: >>> print(my_rna)"
        return self.sequence
    
    def __len__(self):
        return len(self.sequence)
    
    def __getitem__(self, index):
        return self.sequence[index]
    
    @staticmethod
    def generate_rna(n: int):
        """
        This function generate a random RNA sequence of length n.

        :param n: The length of the RNA sequence to generate
        """
        if not isinstance(n, int) or n <= 0:
            raise TypeError("n must be a positive integer")
        
        bases = ['A', 'C', 'G', 'U']
        rna_seq = ''.join(random.choice(bases) for _ in range(n))
        return rna_seq
        
    def reverse_transcribe(self):
        """
        This function returns the reverse transcribed DNA to an RNA sequence
        """
        dna_seq = self.sequence.replace('U', 'T')
        return Dna(dna_seq)
    

    # TODO: Add more methods to Rna class.
    # TODO: Find the codon frequency of the RNA
    # TODO: Splice site identification site
    # TODO: Categorise the RNA, is it mRNA, tRNA, rRNA
    def find_hairpins(self, min_length: int = 3):
        # [x]: Try and implement a function that finds hairpin regions
        """
        This function searches the RNA for regions where it forms a hairpin

        :params min_length: The minimum length of the a sequence in the RNA that that has a reverse complement nearby.
        :returns: The two complement sequences and their index positions 
        """
        if not isinstance(min_length, int) or min_length < 3:
            raise TypeError("The minimum length has to be an integer >= 3 for stability")
        
        pair_map = {'A': 'U', 'U': 'A', 'G': 'C', 'C': 'G'}
        
        results = []
        seen_stems = set()
        seq_len = len(self.sequence)

        for i in range(seq_len):
            for j in range(i + min_length + 3, seq_len - min_length + 1):
                stem_a_seed = self.sequence[i : i + min_length]
                stem_b_seed = self.sequence[j : j + min_length]

                target_seed = ''.join(pair_map.get(base, 'N') for base in stem_a_seed)[::-1]

                if stem_b_seed == target_seed:
                    left = i
                    right = j
                    curr_length = min_length

                    while left > 0 and (right + curr_length) < seq_len:
                        base_l = self.sequence[left - 1]
                        base_r = self.sequence[right + curr_length]

                        if pair_map.get(base_l) == base_r:
                            left -= 1
                            curr_length += 1
                        else:
                            break
                
                    stem_id = (left, right, curr_length)
                    if stem_id not in seen_stems:
                        results.append({
                            "stem_a_idx": left,
                            "stem_b_idx": right,
                            "sequence": self.sequence[left : left + curr_length],
                            "length": curr_length,
                            "loop_size": right - (left + curr_length)
                        })
                        seen_stems.add(stem_id)
        
        return sorted(results, key=lambda x: x['length'], reverse=True)