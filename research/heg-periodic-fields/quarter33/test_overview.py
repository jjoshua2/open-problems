# SPDX-License-Identifier: Apache-2.0
"""In-memory negative controls for the production summary replay."""
from copy import deepcopy
import overview


def duplicate(card):
    overview.direct(card)


def same_stream_labels(card):
    card['cfg']['shift']=card['cfg']['seed']


def price_change(card):
    card['sums'][0][card['names'].index('priceForm')][0]+=1.


def gain_change(card):
    card['sums'][1][card['names'].index('baseline')][0]-=1.


def changed_dispersion(card):
    # Unchanged full numerator and denominator, different chain uncertainty.
    k=card['names'].index('E')
    card['sums'][0][k][0]+=5.
    card['sums'][1][k][0]-=5.


def old_seed_new_digest(card):
    overview.direct(card)
    card['bank']='different'
    card['motion']['chainIDs']=[str(i) for i in range(8)]


if __name__=='__main__':
    original=overview.read('quarter33/batch2/C11.json')
    overview.direct(original)
    for mutate in (duplicate,same_stream_labels,price_change,gain_change,
                   changed_dispersion,old_seed_new_digest):
        overview.SEEN.clear()
        overview.BANKS.clear()
        x=deepcopy(original)
        mutate(x)
        try:
            overview.direct(x)
        except AssertionError:
            print('rejected',mutate.__name__)
            continue
        raise AssertionError(mutate.__name__)
