def analyze_fasta(filename):
    with open(filename, "r") as file:
        current_header = None
        sequence_parts = []

        for line in file:
            line = line.strip()

            if not line:
                continue

            if line.startswith(">"):
                if current_header is not None:
                    sequence = "".join(sequence_parts).upper()
                    process_sequence(current_header, sequence)

                current_header = line[1:]
                sequence_parts = []
            else:
                sequence_parts.append(line)

        if current_header is not None:
            sequence = "".join(sequence_parts).upper()
            process_sequence(current_header, sequence)


def process_sequence(header, sequence):
    print(f"\nHeader: {header}")

    for base in ("A", "C", "G", "T", "N"):
        print(f"{base}: {sequence.count(base):,}")

    print("N segments:")
    i = 0
    length_seq = len(sequence)
    segment_num = 1

    while i < length_seq:
        if sequence[i] == "N":
            start = i
            run_len = 1
            i += 1

            while i < length_seq and sequence[i] == "N":
                run_len += 1
                i += 1

            print(f"  {segment_num}) Start index: {start:,}, Length: {run_len:,}")
            segment_num += 1
        else:
            i += 1


# Ask for filename
filename = input("Enter FASTA file name: ").strip()
analyze_fasta(filename)