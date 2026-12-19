"""A finite, randomized decision code for 256 iid ternary gains and four later fees.

A fee index j denotes price j/256 per person. The decoder knows the net total.
After forming the message, do not redraw it when the price changes.
This code is a mathematical example. Its 15-case average is design dependent.
"""
from math import isqrt
from operator import index
from random import randrange

N = 256
FEES = (0, 1, 4, 12)
# Starting at S=1 each pair specifies a highest payable fee and the run length.
RUNS = ((0, 7), (1, 3), (4, 4), (1, 2), (4, 5), (1, 2), (4, 4),
        (1, 1), (4, 1), (1, 1), (4, 2), (12, 1), (4, 1), (12, 1),
        (4, 1), (12, 1), (4, 1), (12, 218))
PRICE = (-1,) + tuple(j for j,k in RUNS for _ in range(k))
KEEP = 962_034_799
DENOMINATOR = 320_000_000_000


def numerator(net, changes):
    net, changes = index(net), index(changes)
    if not abs(net) <= changes <= N or (changes - net) % 2:
        raise ValueError("need consistent integer net and disagreement counts")
    if net <= 0:
        return 0
    v = N*changes - net**2
    r = max(32, 1 + isqrt(max(v-1,0)))
    return KEEP * min(320,max(0,320*(net-PRICE[net])+160-33*r))


def encode(gains, draw=randrange):
    """Use one draw uniform on {0,...,DENOMINATOR-1}, independent of the data."""
    count = net = changes = 0
    for g in gains:
        g = index(g)
        if g not in (-1,0,1):
            raise ValueError("each gain must be minus one, zero, or one")
        count += 1
        net += g
        changes += abs(g)
    if count != N:
        raise ValueError("this fixed code requires exactly 256 people")
    value = numerator(net,changes)
    ticket = index(draw(DENOMINATOR))
    if not 0 <= ticket < DENOMINATOR:
        raise ValueError("invalid random draw")
    return net, int(ticket < value)


def buy(net, bit, fee):
    """Query a retained pair (public net count, one extra bit)."""
    net, bit, fee = index(net), index(bit), index(fee)
    if not -N <= net <= N or bit not in (0,1) or fee not in FEES:
        raise ValueError("invalid total, bit, or fee index")
    return bool(bit and net > 0 and fee <= PRICE[net])
