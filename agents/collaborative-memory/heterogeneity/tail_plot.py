"""Exact marginal probabilities for the single-market figure in tails.tex."""
import argparse
import csv
from fractions import Fraction as F
from pathlib import Path

from tail import masses


def rows():
    n,d=811,F(1,30)
    r=(1-(n-1)*d*d)/2
    x,c=masses(n,(r+d)/2,(r-d)/2)
    y,b=masses(n,(1-r)/2,(1-r)/2)
    assert c and b
    small=[F(i+j,2*c) for i,j in zip(x,x[::-1])]
    wide=[F(i,b) for i in y]
    for law in (small,wide):
        assert sum(law)==1 and law==law[::-1]
        assert sum((i-n)**2*v for i,v in enumerate(law))==n*(1-r)
    print("Equal variance per row",float(1-r))
    for law in (small,wide):
        print("tail",float(2*sum(law[n+46:])),"outside figure",float(2*sum(law[n+101:])))
    for j in range(-100,101):
        yield j,format(float(small[n+j]),".13g"),format(float(wide[n+j]),".13g")


if __name__=="__main__":
    cli=argparse.ArgumentParser()
    cli.add_argument("--out",type=Path,default=Path(__file__).parent/"tail-plot.csv")
    args=cli.parse_args()
    with args.out.open("w") as f:
        w=csv.writer(f,lineterminator="\n")
        w.writerow(("difference","positive","negative"))
        w.writerows(rows())
