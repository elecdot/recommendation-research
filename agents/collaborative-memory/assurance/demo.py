"""Inspect one synthetic archive without disclosing its latent rows to the planner."""
from argparse import ArgumentParser
import json

import numpy as np

from frontier import plan
from simulate import B, N, NAMES, PHI, SEED, F, mixture


def example(index,rep):
    rng=np.random.default_rng([SEED,index,rep])
    laws=mixture(index,rep,rng)
    counts=rng.multinomial(N,laws[rng.integers(len(laws),size=B)])@PHI
    def panel(size):
        # Only a commissioned call generates the outcome. Each bit is
        # the parity product of a fresh row in an independent market.
        return int(rng.binomial(size,(1+laws.mean(axis=0)@F)/2))
    return counts,panel,rng


if __name__=="__main__":
    cli=ArgumentParser(description=__doc__)
    cli.add_argument("--scenario",choices=NAMES,default="dirichlet_050")
    cli.add_argument("--rep",type=int,default=0,choices=range(256),metavar="0..255")
    cli.add_argument("--price",type=float,default=.10,help="switch cost, in hits per switch")
    cli.add_argument("--fee",type=float,default=.04,help="audit cost amortized per request")
    cli.add_argument("--cap",type=float,default=1.)
    cli.add_argument("--audit-size",type=int,default=B)
    args=cli.parse_args()
    counts,read,coins=example(NAMES.index(args.scenario),args.rep)
    proposed=plan(counts,N,args.price,args.audit_size)
    # All fields in the first JSON record precede any additional data.
    pre=dict(scenario=args.scenario,rep=args.rep,switch_price=args.price,
             panel_fee=args.fee,conditional_net_gain=proposed.gain_intervals(),
             switch_if_no_panel=proposed.probability.tolist(),
             update_if_purchased=(proposed.after<proposed.risk).tolist(),
             bound_reduction=proposed.value_bound_change(),
             purchase_probability=proposed.purchase_probability(args.fee,args.cap),
             expected_regret_upper=proposed.upper_regret(args.fee,args.cap))
    print(json.dumps(pre,indent=2))
    post=proposed.deploy(args.fee,read,coins,cap=args.cap)
    print(json.dumps(dict(purchased=post.purchased,switch=post.switch),indent=2))
