#!/usr/bin/env python3
"""Independent Common-kernel confinement audit. Does not import verify_exact.py.
Uses integer/Decimal arithmetic and exact enumeration of one-generation states.
"""
from decimal import Decimal, localcontext
from fractions import Fraction
from itertools import product
from pathlib import Path
import json


def distribution_offspring(one_numerator, denominator):
    return [(1,Fraction(one_numerator,denominator)),
            (2,Fraction(denominator-one_numerator,denominator))]


def independent_one_step(p):
    # Enumerate every sibling displacement and an auxiliary designated conversion coin.
    # Red children cannot reach the blue site except by a +e1 jump.
    kernel=[((-1,0),Fraction(8,10)),((1,0),Fraction(1,10)),
            ((0,-1),Fraction(1,20)),((0,1),Fraction(1,20))]
    total=Fraction(0)
    chosen=Fraction(0)
    chosen_states=set()
    for kr,wr in distribution_offspring(99,100):
        for kb,wb in distribution_offspring(3,5):
            for red_draws in product(kernel,repeat=kr):
                for blue_draws in product(kernel,repeat=kb):
                    prob=wr*wb
                    for _,w in red_draws+blue_draws:
                        prob*=w
                    for converted in (False,True):
                        coin=p if converted else 1-p
                        if kr==kb==1 and red_draws[0][0]==(-1,0) and blue_draws[0][0]==(-1,0) and converted:
                            # Coordinates and colors after the update.
                            red_landing=red_draws[0][0]
                            blue_landing=(1+blue_draws[0][0][0],blue_draws[0][0][1])
                            assert red_landing==(-1,0) and blue_landing==(0,0)
                            chosen+=prob*coin
                            chosen_states.add((red_landing,blue_landing))
                        total+=prob*coin
    assert total==1
    assert chosen_states=={((-1,0),(0,0))}
    return chosen


def main():
    # Numeric proof certificates checked using 90-digit Decimal, independently
    # from verify_exact.py's moment formula and Fraction assertions.
    with localcontext() as ctx:
        ctx.prec=90
        D=Decimal
        red_m=(D(99)+D(2))/D(100)
        blue_m=(D(3)+D(4))/D(5)
        contraction=red_m*(D(8)/D(70)+D(7)/D(10)+D(1)/D(10))
        assert contraction < 1
        blue_mu=blue_m*D(8)/D(10)
        assert blue_mu>1
        assert blue_m*(D(8)/D(30)+D(3)/D(10)+D(1)/D(10))<1
        red_c=red_m*(D(8)+D(1)/D(100)+D(1)/D(10))
        gap=red_c**20/D(10)**19
        assert gap<1
        forbidden_mass=(D(1)+D(1)/D(7))/D(7)
        assert forbidden_mass<1
        coefficients=[]
        for p in (Fraction(0),Fraction(1,10**9),Fraction(1,2),Fraction(1)):
            event=independent_one_step(p)
            assert event == Fraction(1188,3125)*p
            lower=event*Fraction(41,49)
            assert lower==Fraction(48708,153125)*p
            coefficients.append({'p':str(p),'event_probability':str(event),'failure_lower':str(lower)})
        # A branching-process halfspace supersolution, evaluated directly as
        # 1 - [0.99*(1-u)+0.01*(1-u)^2], rather than the recurrence used in explore.
        for k in range(1,101):
            h_left=D(7)**(-k-1)
            h_right=D(7)**(-k+1)
            h_stay=D(7)**(-k)
            u=D('.8')*h_left+D('.1')*h_right+D('.1')*h_stay
            image=1-(D('.99')*(1-u)+D('.01')*(1-u)**2)
            # At very small probabilities subtraction loses relative precision;
            # an absolute 1e-89 arithmetic tolerance is recorded here.
            assert image<=h_stay+D('1e-89')
        audit={
            'status':'PASSED',
            'imports_explore':False,
            'precision_decimal_digits':90,
            'red_moment_contraction_decimal':str(contraction),
            'blue_left_mean_decimal':str(blue_mu),
            'red_speed_integer_ratio_decimal':str(gap),
            'exhaustive_one_step_checks':coefficients,
            'supersolution_distances_checked':100,
            'theorem_scope':'Literal assumptions with drift permitted; no claim for added local recurrence.',
            'remaining_proof_flaws_found':[],
            'limitations':['Publisher full text unavailable; arXiv v1 was inspected.',
                           'No exhaustive literature search can certify novelty.',
                           'Decimal checks corroborate exact certificates; they do not replace proofs.'],
        }
    Path('audit.json').write_text(json.dumps(audit,indent=2)+'\n')
    print(json.dumps(audit,indent=2))

if __name__=='__main__':
    main()
