"""Writes long_prot.fa and long_nucl.fa: sequences around the sizes at which the data loader splits them."""
import random
random.seed(7)
LENGTHS = [1, 2, 3, 500, 1023, 1024, 1025, 1026, 3000, 65535, 65536, 65537, 65538, 131072, 131073, 200001]
for name, letters, rare in (("nucl", "ACGT", "NRYKMSWBDHV"), ("prot", "ACDEFGHIKLMNPQRSTVWY", "XBZUO*")):
    with open(f"long_{name}.fa", "w") as f:
        for i, n in enumerate(LENGTHS):
            s = random.choices(letters, k=n)
            for _ in range(i % 4 * n // 400):
                s[random.randrange(n)] = random.choice(rare)
            if i % 5 == 4 and n > 600:
                at = random.randrange(n - 500)
                s[at:at + 400] = ("N" if name == "nucl" else "X") * 400
            acc = ("NM_" if name == "nucl" else "NP_") + str(100000 + i)
            title = f">ref|{acc}.{1 + i % 3}| {name} of length {n} [a [b] c]"
            if i % 3 == 1:
                title += f"\x01gb|{'AB' if name == 'nucl' else 'AAB'}{100000 + i}.1| other defline {i}\x01lcl|local{i} a third one"
            f.write(title + "\n")
            s = "".join(s)
            f.writelines(s[k:k + 80] + "\n" for k in range(0, n, 80))
