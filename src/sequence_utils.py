"""
FASTA parser and DNA sequence utilities
"""

import re
import os


def parse_fasta(text: str) -> dict:
    """Parse FASTA format text into {name: sequence} dict."""
    sequences = {}
    current_name = None
    current_seq = []

    for line in text.strip().splitlines():
        line = line.strip()
        if not line:
            continue
        if line.startswith('>'):
            if current_name:
                sequences[current_name] = ''.join(current_seq)
            current_name = line[1:].split()[0]
            current_seq = []
        else:
            current_seq.append(line)

    if current_name:
        sequences[current_name] = ''.join(current_seq)

    return sequences


def parse_fasta_file(filepath: str) -> dict:
    """Load and parse a FASTA file."""
    with open(filepath, 'r') as f:
        return parse_fasta(f.read())


def validate_sequence(sequence: str) -> tuple:
    """Return (is_valid, cleaned_sequence, warning)."""
    seq = sequence.upper().strip()
    invalid = set(seq) - set('ATGCN\n\r\t ')
    cleaned = ''.join(c for c in seq if c in 'ATGC')
    if not cleaned:
        return False, '', 'Sequence contains no valid DNA bases (A/T/G/C).'
    if invalid:
        return True, cleaned, f"Non-standard characters removed: {', '.join(sorted(invalid))}"
    return True, cleaned, ''


def generate_random_sequence(length: int = 500, gc_bias: float = 0.5) -> str:
    """Generate a random DNA sequence with optional GC bias."""
    import random
    at = 1 - gc_bias
    weights = [at/2, at/2, gc_bias/2, gc_bias/2]  # A, T, G, C
    bases = ['A', 'T', 'G', 'C']
    return ''.join(random.choices(bases, weights=weights, k=length))


def reverse_complement(sequence: str) -> str:
    comp = {'A': 'T', 'T': 'A', 'G': 'C', 'C': 'G'}
    return ''.join(comp.get(b, 'N') for b in reversed(sequence.upper()))


SAMPLE_SEQUENCES = {
    "Human_BRCA1_fragment": (
        "ATGGATTTATCTGCTCTTCGCGTTGAAGAAGTACAAAATGTCATTAATGCTATGCAGAAAATCTTAGAGTGTCCC"
        "ATCTGTCTGGAGTTGATCAAGGAACCTGTCTCCACAAAGTGTGACCACATATTTTGCAAATTTTGCATGCTGAAAC"
        "TTCTCAACCAGAAGAAAGGGCCTTCACAGTGTCCTTTATGTAAGAATGATATAACCAAAAGAAGAGCAACACAATG"
        "AACAAAGCAGATGATACAAAATCACTGAGAATAAATGCACCATGATGAATGAAATGGAAAATGAACAGATTGAAA"
        "TGAAACAAATGGAGCAAGAGAATGAAGTTTCTGAGCAAGCCCAGAAGAAAGAAGAGGAGTTCTCAGAAGATGAAG"
    ),
    "Mouse_Brca1_fragment": (
        "ATGGATTTATCTGCTCTTCGCGTTGAAGAAGTACAAAATGTCGTTAATGCTATGCAGAAAATCTTAGAGTGTCCC"
        "ATCTGTCTGGAATTGATCAAGGAGCCTGTCTCCACAAAGTGTGACCACATATTTTGCAAATTTTGCATGCTGAAAC"
        "TTCTCAGCCAGAAGAAAGGGCCTTCACAGTGTCCTTTATGTAAGAATGATATAACCAAAAGAAGAGCAACACAATG"
        "AGCAAAGCAGACGATACAAAATCACTGAGAATAAATGCACCATGATGAATGAAATGGAAAATGAACAGATTGAAA"
        "TGAAACAAATGGAGCAAGAGAATGAAGTTTCTGAGCAAGCCCAGAAGAAAGAAGAGGAGTTCTCAGAAGATGAAG"
    ),
    "E_coli_16S_rRNA": (
        "AAATTGAAGAGTTTGATCATGGCTCAGATTGAACGCTGGCGGCAGGCCTAACACATGCAAGTCGAACGGTAACAG"
        "GAAGAAGCTTGCTCTTTGCTGACGAGTGGCGGACGGGTGAGTAATGTCTGGGAAACTGCCTGATGGAGGGGGATA"
        "ACTACTGGAAACGGTAGCTAATACCGCATAACGTCGCAAGACCAAAGAGGGGGACCTTCGGGCCTCTTGCCATCGG"
        "ATGTGCCCAGATGGGATTAGCTAGTAGGTGGGGTAACGGCTCACCTAGGCGACGATCCCTAGCTGGTCTGAGAGG"
        "ATGACCAGCCACACTGGAACTGAGACACGGTCCAGACTCCTACGGGAGGCAGCAGTGGGGAATATTGCACAATGG"
    ),
    "Yeast_ACT1": (
        "ATGTTCCCAGGTATTGCCGAAAGAATGCAAATTAAGAGAATGCCTCTTGTTATCTTTTCTGCTTTTAATGTTATG"
        "AAAGAATTATTTTTCTACGAAGAAGAATATCGTTTACATGAGAGTTTTAATTATCAAAGAAATGGGAGTTGCTGAT"
        "TTTAATGTCGGTATTGTTTGTTTTAAAGACTTTATCATCACCAACAGCAGTTGGTGGTGGTACCACCATGTACCCT"
        "GGTATCGTTTTGGACTCTGGTGATGGTGTCACCCACACTGTGCCAATTTACGAAGGTTTCGCTGGTGATGATGCC"
        "CCAGAAGCTCTTTTCCAGCCATCTTTCTTGGGTGAAGATGGTGTTTCTTCAATCAAAGAAATGTACCCAGCTTTC"
    ),
    "Synthetic_Random": (
        "GCTAGCTAGCTAGCTAGCTATGCATGCATGCATGCATGCTAGCTAGCTAGCTAGCTAGCTAGCTATGCATGCATG"
        "CATGCATGCTAGCTAGCTAGCTAGCTAGCTAGCTATGCATGCATGCATGCATGCTAGCTAGCTAGCTAGCTAGCTA"
        "GCTATGCATGCATGCATGCATGCTAGCTAGCTAGCTAGCTAGCTAGCTATGCATGCATGCATGCATGCTAGCTAG"
        "CTAGCTAGCTAGCTAGCTATGCATGCATGCATGCATGCTAGCTAGCTAGCTAGCTAGCTAGCTATGCATGCATGCA"
        "TGCATGCTAGCTAGCTAGCTAGCTAGCTAGCTATGCATGCATGCATGCATGCTAGCTAGCTAGCTAGCTAGCTAGC"
    ),
}
