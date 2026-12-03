"""Write synthetic data/frozen/ files with known answers. Run ONLY in a scratch copy of the repo."""
import random, csv, os
random.seed(1)
def rnd(n): return ''.join(random.choice('ACGT') for _ in range(n))
comp = {'A': 'T', 'C': 'G', 'G': 'C', 'T': 'A'}
def rc(s): return ''.join(comp[c] for c in reversed(s))
F12 = 'GTCGGTAAAACTCGTGCCAGC'; R12 = 'CATAGTGGGGTATCTAATCCCAGTTTG'
FCOI = 'GGAACAGGATGAACAGTATACCCCCC'; RCOI = 'TAAACTTCAGGGTGACCAAAAAATCA'  # concrete versions of degenerate primers
sp = ['Callinectes sapidus', 'Crassostrea virginica', 'Morone saxatilis', 'Paralichthys dentatus', 'Micropogonias undulatus']
shared12 = rnd(170)
rows = []; fa = {'12S': [], 'COI': []}; n = 0
for s in sp:
    for mk, F, R, L in [('12S', F12, R12, 170), ('COI', FCOI, RCOI, 313)]:
        if s in ('Callinectes sapidus', 'Crassostrea virginica') and mk == '12S':
            recs = [rnd(500), rnd(500)]                              # no MiFish site
        else:
            ins = rnd(L)
            recs = [rnd(50) + F + ins + rc(R) + rnd(50),             # good
                    rnd(50) + F + ins + rc(R) + rnd(80),             # duplicate haplotype
                    rc(rnd(40) + F + rnd(L) + rc(R) + rnd(40)),      # reverse strand
                    rnd(30) + F + rnd(60) + rc(R) + rnd(30)]         # too short
            if mk == '12S' and s in ('Morone saxatilis', 'Paralichthys dentatus'):
                recs.append(rnd(20) + F + shared12 + rc(R) + rnd(20))  # shared across species
        for seq in recs:
            n += 1; acc = f'TEST{n:04d}.1'
            rows.append([s, mk, 99, acc, s, 'synthetic', len(seq), 'synthetic'])
            fa[mk] += [f'>{acc}|{s.replace(" ", "_")}|{mk}', seq]
# Forward-primer-only record (reverse site trimmed off, as in many GenBank barcodes).
# Added after the loop so the random sequences above are unchanged.
n += 1; acc = f'TEST{n:04d}.1'; s = 'Callinectes sapidus'
seq = rnd(50) + FCOI + rnd(313)                                      # rescued, 313 bp
rows.append([s, 'COI', 99, acc, s, 'synthetic', len(seq), 'synthetic'])
fa['COI'] += [f'>{acc}|{s.replace(" ", "_")}|COI', seq]
os.makedirs('data/frozen', exist_ok=True)
with open('data/frozen/accessions.csv', 'w', newline='') as f:
    w = csv.writer(f)
    w.writerow(['species_query', 'marker', 'total_in_genbank', 'accession', 'organism', 'title', 'length', 'retrieved'])
    w.writerows(rows)
for mk in fa:
    open(f'data/frozen/raw_{mk}.fasta', 'w').write('\n'.join(fa[mk]) + '\n')
print(n, 'synthetic records written to data/frozen/')
