# SPDX-License-Identifier: Apache-2.0
"""Map experiment labels to the five fields of a catalog instance."""
SUFFIXES = ('', 'near', 'spectral', 'adapt', 'close', 'density', 'fit', 'tune')

def key_for(label):
    fields = label.split('_')
    if len(fields) not in (5, 6) or fields[1] != 'P':
        raise ValueError(label)
    if len(fields) == 6 and fields[5] not in SUFFIXES[1:]:
        raise ValueError(label)
    return '_'.join(fields[:5])

def seed_offset(label):
    key_for(label)
    return 100000 * SUFFIXES.index(label.split('_')[5] if label.count('_') == 5 else '')

SELECTED = ('58_P_29_29_30', '74_P_37_37_30', '90_P_45_45_30_near', '114_P_57_57_30_tune',
            '57_P_57_0_75', '69_P_69_0_75', '113_P_113_0_75_adapt',
            '114_P_57_57_50_fit')
