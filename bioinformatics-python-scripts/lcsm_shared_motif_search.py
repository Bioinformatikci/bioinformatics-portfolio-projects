"""Find the longest motif shared by every sequence in a FASTA file."""
import sys


def read_fasta(filepath):
    sequences = []
    current = []
    with open(filepath, "r", encoding="utf-8") as file:
        for line in file:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if current:
                    sequences.append("".join(current))
                current = []
            else:
                current.append(line)
    if current:
        sequences.append("".join(current))
    return sequences


def longest_shared_motif(sequences):
    if not sequences:
        return ""
    shortest = min(sequences, key=len)
    for length in range(len(shortest), 0, -1):
        for start in range(len(shortest) - length + 1):
            motif = shortest[start:start + length]
            if all(motif in sequence for sequence in sequences):
                return motif
    return ""


def main():
    filepath = sys.argv[1] if len(sys.argv) > 1 else "sequences.fasta"
    print(longest_shared_motif(read_fasta(filepath)))


if __name__ == "__main__":
    main()
