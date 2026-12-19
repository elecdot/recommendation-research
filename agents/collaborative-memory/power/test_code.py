"""Exhaustive application-level check of the code against the calibration tables."""
from fractions import Fraction

from finite import DEN, FEES, N, vector
from limits import BASE, SCENARIOS, joint
from onebit import DENOMINATOR, KEEP, PRICE, buy, encode, numerator


def test():
    assert len(PRICE)==N+1
    for h in range(N+1):
        for k in range(h+1):
            s=2*k-h
            data = [1]*k+[-1]*(h-k)+[0]*(N-h)
            numer=numerator(s,h)
            for ticket in {0, DENOMINATOR-1, numer, numer-1}:
                if 0<=ticket<DENOMINATOR:
                    assert encode(data, lambda n: ticket)==(s, int(ticket<numer))
            for bit in (0,1):
                accepted=[buy(s,bit,j) for j in FEES]
                assert accepted==sorted(accepted,reverse=True)
            for j in FEES:
                chance=numer*int(buy(s,1,j))
                assert not buy(s,0,j)
                assert chance*DEN <= vector(h,s,j)[-1]*KEEP*320
    total=0
    for j,q,mu in SCENARIOS:
        for h,s,weight in joint(q,mu):
            if buy(s,1,j):
                total+=weight*numerator(s,h)
    mean=Fraction(total,len(SCENARIOS)*BASE*DENOMINATOR)
    assert Fraction("0.53004632")<mean<Fraction("0.53004633")
    print("All 33153 samples by count pair verified. Mean across 15 cases",float(mean))
    for case in ((1,1,2),(-257,0,0),(256,2,12)):
        try:
            buy(*case)
        except ValueError:
            pass
        else:
            raise AssertionError(case)
    for gains in ([0]*255,[2]*256):
        try:
            encode(gains)
        except ValueError:
            pass
        else:
            raise AssertionError("invalid sample accepted")


if __name__=="__main__":
    test()
