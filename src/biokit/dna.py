import random

class Dna:
    """
    A class for DNA sequence analysis

    :param sequence: The DNA sequence
    :type sequence: str

    :Example:

        >>> from biokit import Dna
        >>> seq = Dna("ATTCGTAGGATC")
        >>> print(seq)
        ========= DNA SEQUENCE REPORT ==========
        Length:     12 bp
        Stability:  Unstable
        Sequence:   ATTCGTAGGATC
        ----------------------------------------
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

    def __init__(self, sequence):
        self.sequence = sequence.upper()

    def __repr__(self):
        return f"Dna(sequence='{self.sequence}')"
    
    def __str__(self):
        # Calculate some stats for the report
        length = len(self)
        stability = self.analyse_dna()
        
        # Create a nice header and summary
        report = [
            f"{' DNA SEQUENCE REPORT ':=^40}",
            f"Length:     {length} bp",
            f"Stability:  {stability}",
            f"Sequence:   {self.sequence[:20]}...{self.sequence[-10:]}" if length > 30 else f"Sequence:   {self.sequence}",
            f"{'-'*40}"
        ]
        
        return "\n".join(report)
    
    def __len__(self):
        return len(self.sequence)
    
    def __contains__(self, sub_seq):
        return sub_seq.upper() in self.sequence

    def __getitem__(self, index):
        return self.sequence[index]
    
    def __add__(self, other):
        if isinstance(other, type(self)):
            new_seq = self.sequence + other.sequence
        elif isinstance(other, str):
            new_seq = self.sequence + other.upper()
        else:
            raise TypeError("Incompatible types")
        return type(self)(new_seq)
    
    @staticmethod
    def generate_seq(n:int):
        """
        This function generates a random DNA sequence of length n.
        
        :param n: The length of the DNA sequence to generate
        :type n: int
        """
        if not isinstance(n, int) or n <= 0:
            raise TypeError("n must be a positive integer")

        bases = ["a", "c", "g", "t"]
        sequence = ''.join(random.choice(bases) for _ in range(n))
        return sequence
    
    def analyse_dna(self):
        """
        This function analyses the DNA sequence and determines its stability based on GC content. If the GC content is 50% or higher, it is considered "Stable"; otherwise, it is "Unstable".
        """
        count_g = self.sequence.count("G")
        count_c = self.sequence.count("C")
        gc_content = ((count_c + count_g)/ len(self.sequence)) * 100
        if gc_content >= 50:
            return "Stable"
        else:
            return "Unstable"
        
    def to_rna(self):
        """
        This function converts the DNA sequence to RNA by replacing all occurrences of "T" with "U".
        """
        from .rna import Rna
        rna_seq = self.sequence.replace("T", "U")
        return Rna(rna_seq)
    
    def __complement(self):
        """
        This private function computes the complement of the DNA sequence by replacing "A" with "T", "T" with "A", "C" with "G", and "G" with "C".
        """
        # TODO: Should the complement method be private?
        complement_map = {'A': 'T', 'T': 'A', 'C': 'G', 'G': 'C'}
        return ''.join(complement_map[base] for base in self.sequence)
    
    def reverse_complement(self):
        """
        This function computes the reverse complement of the DNA sequence. It first creates a complement by replacing "A" with "T", "T" with "A", "C" with "G", and "G" with "C". Then, it reverses the complemented sequence to get the reverse complement.
        """
        complement_map = {'A': 'T', 'T': 'A', 'C': 'G', 'G': 'C'}
        complement = ''.join(complement_map[base] for base in self.sequence)
        rev_complement = complement[::-1]
        return self.__class__(rev_complement)
    
    def kmer_generator(self, k:int):
        """
        This function generates all possible k-mers (subsequences of length k) from the DNA sequence. It uses a set to store unique k-mers and returns a list of these k-mers.
        :param k: The length of the k-mers to generate
        :type k: int
        """
        kmers = set()
        for i in range(len(self.sequence) - k + 1):
            kmers.add(self.sequence[i:i+k])
        return list(kmers)
    
    def orf_generator(self, type):
        """
        This function generates a list of codons (triplets of nucleotides) from the DNA sequence. It iterates through the sequence in steps of 3 and extracts substrings of length 3 to create the codons.
        After that it slides and begins from the second and third position to capture all possible reading frames.
    
        :param type: The type of strand used. 'c' for coding/sense strand, 't' for template/antisense strand, 'n' for unknown
        :returns: A dictionary of 3 codon lists for single strand type, or 6 codon lists for unknown type.
        """
        # Validate the type parameter
        if type not in ['c', 't', 'n']:
            raise ValueError("Type must be 'c' (coding/sense), 't' (template/antisense), or 'n' (unknown)")
        
        def generate_codons(sequence):
            """Helper function to generate 3 reading frames from a sequence"""
            codons = {"orf1": [], "orf2": [], "orf3": []}
            for i in range(0, len(sequence) - 2, 3):
                codons['orf1'].append(sequence[i:i+3])
            for i in range(1, len(sequence) - 2, 3):
                codons["orf2"].append(sequence[i:i+3])
            for i in range(2, len(sequence) - 2, 3):
                codons["orf3"].append(sequence[i:i+3])
            return codons
        
        class ORFresult:
            def __init__(self, codons_dict):
                self.name1 = list(codons_dict.keys())[0]
                self.name2 = list(codons_dict.keys())[1]
                self.name3 = list(codons_dict.keys())[2]
                self.orf1 = codons_dict[self.name1]
                self.orf2 = codons_dict[self.name2]
                self.orf3 = codons_dict[self.name3]

            def __repr__(self):
                # Sort out the codon lists to show only the first 10 and last 2 codons for readability
                def format_codons(codon_list):
                    return (f"{' '.join(codon_list[:10])} ... {' '.join(codon_list[-2:])}" 
                        if len(codon_list) > 12 
                        else f"{' '.join(codon_list)}")
                
                return (f"\n{' ORF GENERATION RESULT ':=^40}\n"
                        f"{self.name1}: {format_codons(self.orf1)}\n"
                        f"{self.name2}: {format_codons(self.orf2)}\n"
                        f"{self.name3}: {format_codons(self.orf3)}\n"
                        f"{'='*40}")
            
        class UnknownORFresult:
            def __init__(self, template_codons, coding_codons):
                self.t_orf1 = template_codons["orf1"]
                self.t_orf2 = template_codons["orf2"]
                self.t_orf3 = template_codons["orf3"]
                self.c_orf1 = coding_codons["orf1"]
                self.c_orf2 = coding_codons["orf2"]
                self.c_orf3 = coding_codons["orf3"]

            def __repr__(self):
                def format_codons(codon_list):
                    return (f"{' '.join(codon_list[:10])} ... {' '.join(codon_list[-2:])}" 
                        if len(codon_list) > 12 
                        else f"{' '.join(codon_list)}")
                
                return (f"\n{' ORF GENERATION RESULT (UNKNOWN STRAND) ':=^40}\n"
                        f"Template Strand:\n"
                        f"  ORF1: {format_codons(self.t_orf1)}\n"
                        f"  ORF2: {format_codons(self.t_orf2)}\n"
                        f"  ORF3: {format_codons(self.t_orf3)}\n"
                        f"Coding Strand:\n"
                        f"  ORF1: {format_codons(self.c_orf1)}\n"
                        f"  ORF2: {format_codons(self.c_orf2)}\n"
                        f"  ORF3: {format_codons(self.c_orf3)}\n"
                        f"{'='*40}")

        # Select the sequence to process based on the strand type
        if type == 't':
            # For template strand, use the complement
            sequence = self.__complement()
            return ORFresult(generate_codons(sequence))
        elif type == 'c':
            # For coding, use the sequence as-is
            sequence = self.sequence
            return ORFresult(generate_codons(sequence))
        else:
            # For unknown, generate codons for both template and coding strands
            template_codons = generate_codons(self.__complement())
            coding_codons = generate_codons(self.sequence)
            
            # Return 6 reading frames: 3 from template (t_orf1-3) and 3 from coding (c_orf1-3)
            return UnknownORFresult(template_codons, coding_codons)
    
    def translate(self, type, result="ab"):
        """
        The function translate takes the DNA sequence provided and creates codons using the orf_generator method. It then translates these codons into their corresponding amino acids using the CODON_TABLE. The result is a list of amino acid sequences corresponding to the codons generated from the DNA sequence.
        
        :param type: The type of strand used. 'c' for coding/sense strand, 't' for template/antisense strand, 'n' for unknown
        :param result: The format of the results. 'all' returns all ORFs, 'best' return only the best ORF, 'ab' returns all ORFs plus the best ORF
        :returns: Depending on the result parameter, it can return:
            - 'all': A dictionary of all ORFs with their corresponding amino acid sequences.
            - 'best': A structured object containing the best ORF's name, codons, amino acid sequence, and length.
            - 'ab': A dictionary containing both the full list of ORFs and the best ORF information.
        """
        # Validate the result parameter
        if result not in ['all', 'best', 'ab']:
            raise ValueError("Result must be 'all', 'best', or 'ab'")

        orf_result = self.orf_generator(type)
        # Extract codons dictionary from the ORF result object
        if type == 'n':
            orf_result = orf_result # type: UnknownORFresult # type: ignore
            # For unknown, extract all 6 ORFs
            codons = {
                't_orf1': orf_result.t_orf1,
                't_orf2': orf_result.t_orf2,
                't_orf3': orf_result.t_orf3,
                'c_orf1': orf_result.c_orf1,
                'c_orf2': orf_result.c_orf2,
                'c_orf3': orf_result.c_orf3,
            }
        else:
            # For 'c' or 't', extract the 3 ORFs
            codons = {
                'orf1': orf_result.orf1,
                'orf2': orf_result.orf2,
                'orf3': orf_result.orf3,
            }
        amino_acids = {} 
        for frame, codon_list in codons.items():
            amino_acids[frame] = ''.join(self.CODON_TABLE.get(codon, 'X') for codon in codon_list)

        # Find the best ORF with stringent criteria: starts with M, ends with *, longest
        def find_best_orf(amino_acids_dict, codons_dict):
            """
            Find the best ORF based on:
            1. Contains start codon (M) and stop codon (*)
            2. Is the longest valid ORF
            3. Trim to start and stop codons
            """
            best_key = None
            best_length = 0
            best_protein = None
            best_codons = None
            
            for frame, protein in amino_acids_dict.items():
                # Check if protein has both start (M) and stop (*) codons
                if 'M' in protein and '*' in protein:
                    # Find the first M and last *
                    start_idx = protein.index('M')
                    stop_idx = protein.find('*', start_idx)

                    # Only consider if stop comes after start
                    if stop_idx > start_idx:
                        # Trim protein from M to * (inclusive)
                        trimmed_protein = protein[start_idx:stop_idx + 1]
                        trimmed_length = len(trimmed_protein)
                        
                        # Keep if it's the longest valid ORF
                        if trimmed_length > best_length:
                            best_length = trimmed_length
                            best_key = frame
                            best_protein = trimmed_protein
                            # Trim codons using the same indices (each amino acid = one codon)
                            best_codons = codons_dict[frame][start_idx:stop_idx + 1]
            
            # If no valid ORF found with start and stop, fall back to longest ORF
            if best_key is None:
                best_key = max(amino_acids_dict, key=lambda x: len(amino_acids_dict[x]))
                best_protein = amino_acids_dict[best_key]
                best_codons = codons_dict[best_key]
            
            return {
                'orf_name': best_key,
                'codons': best_codons,
                'protein': best_protein,
                'length': len(best_codons) # type: ignore
            }
        
        best_orf_info = find_best_orf(amino_acids, codons)

        class TranslationResult:
            def __init__(self, data_dict):
                self.frame = data_dict['orf_name']
                self.protein = data_dict['protein']
                self.codons = data_dict['codons']
                self.length = data_dict['length']

            def __repr__(self):
                # This makes it look pretty automatically when you print it
                codons_line = (f"Codons:  {' '.join(self.codons[:10])} ... {' '.join(self.codons[-2:])}" 
                    if len(self.codons) > 12 
                    else f"Codons:  {' '.join(self.codons)}")
                return (f"\n{' RESULT: ' + self.frame + ' ':=^40}\n"
                        f"Length:  {self.length} residues\n"
                        f"Protein: {self.protein}\n"
                        f"Codons:  {codons_line}\n"
                        f"{'='*40}")
            
        if result == 'all':
            return amino_acids
        elif result == 'best':
            return TranslationResult(best_orf_info)
        else:
            return {
                'all_orfs': amino_acids,
                'best_orf': TranslationResult(best_orf_info)
            }
    def align_global(self, other, match=1, mismatch=-1, gap=-1):
        # HACK: Perhaps implement this using Numpy arrays for better performance and cleaner code?
        """
        Performs a global sequence alignment using the Needleman-Wunsch algorithm.
        
        :param other: Another Dna instance to align against.
        :param match: Score for a matching base.
        :param mismatch: Penalty for a mismatched base.
        :param gap: Penalty for opening/extending a gap.
        :returns: A tuple of (aligned_sequence_1, aligned_sequence_2, alignment_score)
        """
        # Ensure we are comparing two Dna objects
        if not isinstance(other, type(self)):
            raise TypeError("Can only align with another Dna object")

        seq1 = self.sequence
        seq2 = other.sequence
        rows, cols = len(seq1) + 1, len(seq2) + 1

        # Phase 1: Initialization
        # Create a 2D list (matrix) filled with zeros
        matrix = [[0 for _ in range(cols)] for _ in range(rows)]

        # Fill the first row and column with gap penalties
        for i in range(rows):
            matrix[i][0] = i * gap
        for j in range(cols):
            matrix[0][j] = j * gap

        # Phase 2: Matrix Filling
        for i in range(1, rows):
            for j in range(1, cols):
                # Calculate Match/Mismatch score
                if seq1[i-1] == seq2[j-1]:
                    diag_score = matrix[i-1][j-1] + match
                else:
                    diag_score = matrix[i-1][j-1] + mismatch
                
                # Calculate Gap scores
                up_score = matrix[i-1][j] + gap
                left_score = matrix[i][j-1] + gap
                
                # Take the maximum of the three paths
                matrix[i][j] = max(diag_score, up_score, left_score)

        # The bottom-right cell contains the final alignment score
        final_score = matrix[-1][-1]

        # Phase 3: Traceback
        align1, align2 = "", ""
        i, j = len(seq1), len(seq2)

        while i > 0 and j > 0:
            current_score = matrix[i][j]
            
            # Figure out which path we took to get to the current cell
            is_match = seq1[i-1] == seq2[j-1]
            diag_val = match if is_match else mismatch

            # Did we come from the diagonal?
            if current_score == matrix[i-1][j-1] + diag_val:
                align1 += seq1[i-1]
                align2 += seq2[j-1]
                i -= 1
                j -= 1
            # Did we come from above? (Gap in seq2)
            elif current_score == matrix[i-1][j] + gap:
                align1 += seq1[i-1]
                align2 += "-"
                i -= 1
            # We must have come from the left (Gap in seq1)
            else:
                align1 += "-"
                align2 += seq2[j-1]
                j -= 1

        # Finish up any remaining bases if we hit a wall before the top-left corner
        while i > 0:
            align1 += seq1[i-1]
            align2 += "-"
            i -= 1
        while j > 0:
            align1 += "-"
            align2 += seq2[j-1]
            j -= 1

        # The sequences are built backwards during traceback, so we reverse them [::-1]
        self.last_alignment = {
            'align1': align1[::-1],
            'align2': align2[::-1],
            'score': final_score
        }
        
        return self.last_alignment['align1'], self.last_alignment['align2'], self.last_alignment['score']
    
    def format_alignment(self, chunk_size=60):
        """
        Formats the last sequence alignment performed by this Dna object.
        """
        # 1. Check if the object actually has an alignment saved
        if not hasattr(self, 'last_alignment'):
            raise ValueError("No alignment found! Run align_global() first.")
            
        # 2. Grab the data from the object's memory
        align1 = self.last_alignment['align1']
        align2 = self.last_alignment['align2']
        score = self.last_alignment['score']
        
        # 3. Build the middle line showing matches
        match_line = ""
        for base1, base2 in zip(align1, align2):
            if base1 == base2 and base1 != "-":
                match_line += "|"
            elif base1 == "-" or base2 == "-":
                match_line += " "
            else:
                match_line += "."
                
        # 4. Build the final formatted string
        report = [f"=== GLOBAL ALIGNMENT (Score: {score}) ==="]
        for i in range(0, len(align1), chunk_size):
            report.append(align1[i : i + chunk_size])
            report.append(match_line[i : i + chunk_size])
            report.append(align2[i : i + chunk_size])
            report.append("") 
            
        return "\n".join(report)