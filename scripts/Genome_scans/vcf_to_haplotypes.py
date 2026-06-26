import sys

inp = open(sys.argv[1])
out = open(sys.argv[2], "w")

sample_size = int(sys.argv[3])  # required by script

for line in inp:
    parts = line.strip().split()

    pos = parts[0]
    ref = parts[1]
    alt = parts[2]
    gts = parts[3:]

    haplotypes = []

    for gt in gts:
        if gt == "./.":
            haplotypes.append("N")
            continue

        a, b = gt.split("|")

        # each INDIVIDUAL contributes TWO entries
        haplotypes.append(ref if a == "0" else alt)
        haplotypes.append(ref if b == "0" else alt)

    # IMPORTANT: format = POS, allele1, allele2, allele3...
    out.write(pos + "," + ",".join(haplotypes) + "\n")