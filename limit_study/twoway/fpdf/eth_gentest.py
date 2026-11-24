"""eth_gentest.py -- two sorted key files in the format of the Ethereum dumps, for testing eth_split:
   python eth_gentest.py <outdir> <common> <alice_only> <bob_only> [seed]
Writes alice.txt, bob.txt ("0x" + 64 hex digits per line, sorted) and truth.txt (the three counts). For the
parser it also puts one duplicate line into alice.txt and a CRLF line ending into bob.txt.
"""
import os, random, sys


def main():
    out, n, a, b = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4])
    rnd = random.Random(int(sys.argv[5]) if len(sys.argv) > 5 else 1)
    keys = set()
    while len(keys) < n + a + b:
        keys.add('%064x' % rnd.getrandbits(256))
    keys = list(keys)
    rnd.shuffle(keys)
    com, ao, bo = keys[:n], keys[n:n + a], keys[n + a:]
    A = sorted(com + ao)
    B = sorted(com + bo)
    os.makedirs(out, exist_ok=True)
    with open(os.path.join(out, 'alice.txt'), 'w', newline='\n') as f:
        for i, k in enumerate(A):
            f.write('0x' + k + '\n')
            if i == 1000:
                f.write('0x' + k + '\n')     # duplicate
    with open(os.path.join(out, 'bob.txt'), 'w', newline='\n') as f:
        for i, k in enumerate(B):
            f.write('0x' + k + ('\r\n' if i == 2000 else '\n'))
    with open(os.path.join(out, 'truth.txt'), 'w', newline='\n') as f:
        f.write('%d %d %d\n' % (n, a, b))
    print('wrote', out, n, a, b)


if __name__ == '__main__':
    main()
