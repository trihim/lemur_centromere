#!/usr/bin/env python3

'''
This script is used for getting putative centromeric locations in an assembled genome.
Input is a fasta file, which is made getting the repeat motifs from TRF output, and then
analysing the pattern on the dotplot for the length of the repeat motif.
The fasta file is given as the argument.
'''
import csv
import argparse
import subprocess
import multiprocessing as mp #For parallel processing
from itertools import combinations
from Bio import SeqIO, pairwise2
from Bio.SeqRecord import SeqRecord
from Bio.Align import MultipleSeqAlignment, AlignInfo
from collections import Counter
from tqdm import tqdm
import time


def pairwise_identity(seq1, seq2):
    alignment = pairwise2.align.globalxx(seq1, seq2, one_alignment_only=True)[0]
    identical_positions = sum(a == b for a, b in zip(alignment[0], alignment[1]))
    return identical_positions / len(alignment[0])


def process_pair(args):
    seq1, seq2, identity_threshold = args
    identity = pairwise_identity(seq1.seq, seq2.seq)
    if identity >= identity_threshold:
        return (seq1.id, seq2.id, identity)
    return None


def find_most_similar_sequences(fasta_file, identity_threshold, top_n, score_output_file):
    print(f"Reading sequences from {fasta_file}...")
    sequences = list(SeqIO.parse(fasta_file, "fasta"))
    n_sequences = len(sequences)
    print(f"Found {n_sequences} sequences")
    
    similarity_counts = Counter()
    scores = []

    # Calculate total number of comparisons
    total_comparisons = (n_sequences * (n_sequences - 1)) // 2
    n_threads = args.threads
    print(f"Will perform {total_comparisons} pairwise comparisons using {n_threads} threads")

    # Create pairs of sequences to compare
    sequence_pairs = [(seq1, seq2, identity_threshold) 
                     for seq1, seq2 in combinations(sequences, 2)]

    start_time = time.time()
    
    # Use multiprocessing to parallelize comparisons with progress bar
    with mp.Pool(processes=n_threads) as pool:
        results = list(tqdm(
            pool.imap(process_pair, sequence_pairs),
            total=total_comparisons,
            desc="Comparing sequences",
            unit="pairs"
        ))

    elapsed_time = time.time() - start_time
    print(f"\nSequence comparison completed in {elapsed_time:.2f} seconds")

    # Process results with progress tracking
    print("Processing results...")
    for result in tqdm(results, desc="Processing results"):
        if result:
            seq1_id, seq2_id, identity = result
            similarity_counts[seq1_id] += 1
            similarity_counts[seq2_id] += 1
            scores.append((seq1_id, seq2_id, identity))

    if not similarity_counts:
        print("No sequences met the similarity threshold.")
        return []

    print("Finding most similar sequences...")
    most_common_ids = [id for id, _ in similarity_counts.most_common(top_n)]
    most_similar_seqs = [seq for seq in sequences if seq.id in most_common_ids]

    print(f"Writing scores to {score_output_file}...")
    with open(score_output_file, "w", newline="") as f:
        writer = csv.writer(f, delimiter="\t")
        writer.writerow(["Sequence1", "Sequence2", "IdentityScore"])
        for seq1_id, seq2_id, score in scores:
            if seq1_id in most_common_ids or seq2_id in most_common_ids:
                writer.writerow([seq1_id, seq2_id, score])

    if most_similar_seqs:
        top_sequence = most_similar_seqs[0]
        SeqIO.write([top_sequence], "top_1_sequence.fasta", "fasta")
        print(f"Top 1 sequence saved to 'top_1_sequence.fasta'")

    return most_similar_seqs


if __name__ == '__main__':
    # Main body
    parser = argparse.ArgumentParser(description="Find similar sequences in a FASTA file using parallel processing")
    parser.add_argument("fasta_file", help="Input FASTA file")
    parser.add_argument("--threads", type=int, default=4,
                      help="Number of CPU threads to use (default: 4)")
    args = parser.parse_args()

    print(f"\nStarting analysis with:")
    print(f"- Input file: {args.fasta_file}")
    print(f"- Threads: {args.threads}\n")

    fasta_file = args.fasta_file
    score_output_file = "identity_scores.tsv"
    identity_threshold = 0.9  # Adjust this threshold as needed
    top_n = 10  # Number of most similar sequences to return

    start_time = time.time()
    most_similar = find_most_similar_sequences(fasta_file, identity_threshold, top_n, score_output_file)

    # Export sequences
    exported_fasta_file = "exported_sequences.fasta"
    SeqIO.write(most_similar, exported_fasta_file, "fasta")
    print(f"Exported most similar sequences to '{exported_fasta_file}'")
    
    total_time = time.time() - start_time
    print(f"\nTotal execution time: {total_time:.2f} seconds")
