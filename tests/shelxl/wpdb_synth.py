"""A made-up structure for the comparisons of name.pdb (WPDB) with shelxl and for the unit tests: atoms of residue 0 (a
metal on a special position share, a water on a centre), two residues with PARTs and free variables of occupancy, names of
two-letter elements and of four characters, and H atoms (no real structure)."""

HEAD = ['TITL wpdb', 'CELL 0.71073 12.345 13.456 14.567 90 101.5 90', 'ZERR 4 0.002 0.002 0.002 0 0.02 0',
        'LATT 1', 'SYMM -X,0.5+Y,0.5-Z', 'SFAC C H N O CL CO', 'UNIT 40 40 20 20 4 4']
ATOMS = ['CO1 6 0.25000 0.25000 0.25000 11.00000 0.02100 0.02500 =', '    0.02300 0.00200 0.00300 0.00100',
         'CL1 5 0.40000 0.25000 0.25000 11.00000 0.04',
         'O1W 4 0.00000 0.00000 0.00000 10.50000 0.05',
         'RESI 7 ALA',
         'N   3 0.10000 0.60000 0.30000 11.00000 0.03',
         'CA  1 0.15000 0.68000 0.33000 11.00000 0.031 0.029 0.030 =', '    0.001 0.002 0.001',
         'C   1 0.27000 0.66000 0.36000 11.00000 0.03',
         'O   4 0.29000 0.58000 0.40000 11.00000 0.04',
         'PART 1', 'CB  1 0.09000 0.73000 0.40000 21.00000 0.04',
         'PART 2', 'CB  1 0.16000 0.77000 0.27000 -21.00000 0.04',
         'PART 0', 'HA  2 0.15000 0.74000 0.38000 11.00000 -1.2',
         'RESI 12 GLY',
         'N   3 0.34000 0.73000 0.36000 11.00000 0.03',
         'CA  1 0.46000 0.72000 0.40000 11.00000 0.03',
         'HA2A 2 0.46000 0.79000 0.42000 11.00000 0.05',
         'CL12 5 0.70000 0.10000 0.70000 11.00000 1.2',
         'RESI 0']


def text(wpdb, cycles=0):
    return '\n'.join(HEAD + ['L.S. %d' % cycles, 'WGHT 0.1', 'FVAR 1.0 0.6', wpdb] + ATOMS + ['HKLF 4', 'END', ''])
