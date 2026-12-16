"""Exact checks for the bulk rank theorem. Run without optimization."""
import argparse
from collections import Counter
from fractions import Fraction as Ratio
from functools import cache
from itertools import combinations
import json
from math import lcm, prod
from pathlib import Path

import numpy as np
import sympy as sp

if not __debug__:
    raise RuntimeError('Run without -O: the certificate uses assertions')


def identities():
    level, dim, dual, height, index, size, other = sp.symbols('K d h y I m v')
    coord = level * height / 2 - dual
    charge = 12 * (coord + height) + 2 * dual
    ratio = dual / height
    mass = 12 * (level + 20)
    mean = 6 * (level + 2) - 10 * ratio
    center = sp.Rational(12, 25) * level - sp.Rational(6, 5)

    def zero(expr):
        assert sp.cancel(expr) == 0

    casimir = dim * index / size
    contract = size * (2 * casimir**2 + casimir * (casimir - dual)) / (dim * (dim + 2))
    zero(contract - (3 * dim * index**2 / size - dual * index) / (dim + 2))
    adj = contract.subs({index: 2 * dual, size: dim})
    zero(adj - 10 * dual**2 / (dim + 2))
    zero(charge / height - mean)
    second = ((dim + 2) * (adj + 6 * coord * height) + dual * charge) / (3 * dim * height**2)
    zero(second - (level - 2 * ratio + 2 * level * (1 + ratio) / dim))
    zero(level - ratio - other - mean * (6 * (level + 2) - 10 * other) / mass
         + 2 * level / 25 + 100 * (ratio - center) * (other - center) / mass)
    zero(dual + 6 + 6 * coord * height - charge / 2 - 6 * (coord - 1) * (height - 1))
    zero(charge.subs(height, sp.Rational(1, 2)) - (3 * level + 6 - 10 * dual))
    zero(size * (size**2 - 1) * (3 * size**2 - 7) / 60
         - size * (size**2 - 1) / 12 - size * (size**2 - 1) * (size**2 - 4) / 20)
    step = sp.Symbol('step', integer=True)
    weight = size - 1 - 2*step
    zero(sp.summation(weight**2, (step, 0, size-1))/2 - size*(size**2-1)/6)
    zero(sp.summation(weight**4, (step, 0, size-1))/4 - size*(size**2-1)*(3*size**2-7)/60)
    zero(coord/height + level/2 - other - (level-ratio-other))
    rank = sp.Symbol('rank')
    for dimension, coxeter, minimum in [(rank*(rank+2), rank+1, 1),
                                         (rank*(2*rank+1), 2*rank-1, 3),
                                         (rank*(2*rank+1), rank+1, 2),
                                         (rank*(2*rank-1), 2*rank-2, 4)]:
        for gap, strict in [(dimension-rank*(1+coxeter), False),
                            (2*dimension-rank*(1+2*coxeter), True)]:
            coeffs = sp.Poly(gap.subs(rank, rank+minimum), rank).all_coeffs()
            assert all(value >= 0 for value in coeffs) and (not strict or coeffs[-1] > 0)


def types():
    yield from [(6, 78, 12), (7, 133, 18), (8, 248, 30), (4, 52, 9), (2, 14, 4)]
    for rank in range(1, 50):
        yield rank, (rank+1)**2-1, rank+1
        if rank >= 2:
            yield rank, rank*(2*rank+1), rank+1
        if rank >= 3:
            yield rank, rank*(2*rank+1), 2*rank-1
        if rank >= 4:
            yield rank, rank*(2*rank-1), 2*rank-2


def relaxed_bounds():
    scale = 10**6
    budget = 25 * scale
    for rank, dim, dual in types():
        assert rank*(1+dual) <= dim <= 113*rank and 2*dim > rank*(1+2*dual)
    for level in range(4, (49*113+5)//12+1, 4):
        target = 12*level-5
        costs = np.full((50, target+1), budget+1, dtype=np.int64)
        costs[0, 0] = 0
        for rank, dim, dual in types():
            coord = level//4-dual
            half = coord % 2 and coord <= 1 and 12*(2*coord+1)+4*dual >= 0
            price = scale*dim//(1+dual*(2 if half else 1))
            count = 1
            while count*rank <= 49 and count*dim <= target and count*price <= budget:
                rows, cols = count*rank, count*dim
                dest = costs[rows:, cols:]
                np.minimum(dest, costs[:-rows, :-cols] + count*price, out=dest)
                count *= 2
        for total in range(26, 50):
            if costs[total, target] <= budget:
                yield level, total, int(costs[total, target])


def low_rank():
    assert 12*16-5 > 25*7
    for level in range(9, 16):
        for dual in (2, 3):
            coord = Ratio(level, 4)-dual
            if coord.denominator == 1 and coord % 2 and coord <= 1:
                assert 1+2*dual <= 5 and 12*level-5 > 25*5
            else:
                assert 12*level-5 > 25*4
    assert Ratio(91-8, 3) > 25
    pairs = []
    for small in range(1, 31, 4):
        for large in range(2, 12, 3):
            if 3*small+8*large != 91:
                continue
            pairs.append((small, large))
            for unit in range(large+1):
                cost = small + 2*unit + Ratio(8, 3)*(large-unit)
                if cost <= 25:
                    assert unit >= 8 and 3*2*(unit-1) > 30
    assert pairs == [(1,11), (9,8), (17,5), (25,2)]
    return [(level, small, (12*level-5-3*small)//8) for level in range(2, 8)
            for small in range(1, 4*level, 4) if (12*level-5-3*small) % 8 == 0
            and 12*level-5-3*small >= 16]


def families():
    for rank in range(1, 50):
        yield f'A{rank}', rank*(rank+2), rank+1
        if rank >= 2:
            yield f'C{rank}', rank*(2*rank+1), rank+1
        if rank >= 3:
            yield f'B{rank}', rank*(2*rank+1), 2*rank-1
        if rank >= 4:
            yield f'D{rank}', rank*(2*rank-1), 2*rank-2
    yield from [('G2',14,4), ('F4',52,9), ('E6',78,12), ('E7',133,18), ('E8',248,30)]


def dot(left, right):
    return sum(map(int.__mul__, left, right))


class Algebra:
    def __init__(self, name, dim, dual):
        rank = int(name[1:])
        self.name, self.dim, self.dual, self.rank = name, dim, dual, rank
        assert dim >= rank*(1+dual) and 2*dim > rank*(1+2*dual) and dim <= 113*rank
        cartan = 2*sp.eye(rank)
        for pos in range(1, rank):
            cartan[pos-1,pos] = cartan[pos,pos-1] = -1
        if name[0] in 'DE':
            branch = rank-3 if name[0]=='D' else 2
            cartan[-1,-2] = cartan[-2,-1] = 0
            cartan[-1,branch] = cartan[branch,-1] = -1
        if name[0] == 'B': cartan[-2,-1] = -2
        if name[0] == 'C': cartan[-1,-2] = -2
        if name == 'F4': cartan[1,2] = -2
        if name == 'G2': cartan[0,1] = -3
        lengths = [1]*rank
        if name[0]=='B': lengths[-1] = Ratio(1,2)
        if name[0]=='C': lengths[:-1] = [Ratio(1,2)]*(rank-1)
        if name=='F4': lengths[2:] = [Ratio(1,2)]*2
        if name=='G2': lengths[1] = Ratio(1,3)
        gram = cartan.inv()*sp.diag(*map(sp.Rational,lengths))
        assert gram == gram.T
        self.long = lengths.index(1)
        self.gram = gram
        self.metric = [[Ratio(val) for val in row] for row in gram.tolist()]
        self.rows = [tuple(map(int,row)) for row in cartan.tolist()]
        self.word, self.roots = [], []
        basis = [tuple(map(int,row)) for row in sp.eye(rank).tolist()]
        while True:
            pos = next((idx for idx,row in enumerate(basis) if sum(row)>0), None)
            if pos is None: break
            root = basis[pos]
            self.word.append(pos)
            self.roots.append(root)
            for idx, coeff in enumerate(self.rows[pos]):
                if coeff:
                    basis[idx] = tuple(old-coeff*step for old,step in zip(basis[idx],root))
        assert len(set(self.roots)) == len(self.word) == (dim-rank)//2
        root_vectors = set(self.rows)
        pending = list(root_vectors)
        while pending:
            vector = pending.pop()
            for idx,coeff in enumerate(vector):
                if not coeff: continue
                image = tuple(old-coeff*step for old,step in zip(vector,self.rows[idx]))
                if image not in root_vectors:
                    root_vectors.add(image)
                    pending.append(image)
        assert len(root_vectors)==dim-rank
        profile = Counter(vector[self.long] for vector in root_vectors)
        assert max(profile)==2 and profile[2]==1 and profile[1]==2*dual-4
        assert sum(num**4*count for num,count in profile.items())==4*(dual+6)
        self.heights = list(map(sum,self.roots))
        self.den = prod(self.heights)
        self.columns = [tuple(col) for col in zip(*self.roots)]
        self.probe, self.norm = self.direction([1]*rank)
        scale = dot(self.rows[self.long],self.probe)
        self.radial = [sum(Ratio(num,scale*den) for num,den in zip(col,self.heights) if num) for col in self.columns]

    def direction(self, labels):
        vector = self.gram*sp.Matrix(labels)
        scale = lcm(*(int(val.q) for val in vector))
        probe = tuple(int(val*scale) for val in vector)
        return probe, scale*dot(probe,labels)

    def irreps(self, limit):
        def descend(labels, start, terms):
            for pos in range(start,self.rank):
                updated = tuple(map(int.__add__,terms,self.columns[pos]))
                size = prod(updated)//self.den
                if size <= limit:
                    labels[pos] += 1
                    yield tuple(labels),size
                    yield from descend(labels,pos,updated)
                    labels[pos] -= 1
        yield from descend([0]*self.rank,0,self.heights)

    def character(self, labels):
        weights = {labels:1}
        for pos in self.word:
            result = Counter()
            row = self.rows[pos]
            for weight, count in weights.items():
                degree = weight[pos]
                if degree >= 0: result[weight] += count
                for step in range(1,degree+1) if degree>=0 else range(degree+1,0):
                    shifted = tuple(old-step*delta for old,delta in zip(weight,row))
                    result[shifted] += count if degree>=0 else -count
            weights = {key:val for key,val in result.items() if val}
            assert min(weights.values()) > 0
        return weights

    def check(self, weights, size):
        assert sum(weights.values()) == size
        charges = Counter()
        square = laplace = 0
        gradient = [0]*self.rank
        for weight, count in weights.items():
            charges[weight[self.long]] += count
            value = dot(weight,self.probe)
            square += count*value**2
            if value:
                support = [(idx,val) for idx,val in enumerate(weight) if val]
                norm = sum(left*right*self.metric[row][col] for row,left in support for col,right in support)
                laplace += 12*count*norm*value**2
                factor = count*value**3
                for idx, label in enumerate(weight):
                    if label: gradient[idx] += factor*label
        index = Ratio(sum(num**2*count for num,count in charges.items()),2)
        fourth = Ratio(sum(num**4*count for num,count in charges.items()),4)
        assert square == index*self.norm and fourth >= index/2
        if size==self.dim and index==2*self.dual and max(charges)==2:
            assert charges[2]==1 and fourth==self.dual+6
        laplace += 8*sum(num*coeff for num,coeff in zip(gradient,self.radial))
        contraction = laplace/(4*(self.dim+2)*self.norm)
        assert contraction == (3*self.dim*index**2/size-self.dual*index)/(self.dim+2), (self.name,size,index,contraction)
        return index, fourth, contraction


def check_characters():
    totals = Counter()
    for data in families():
        algebra = Algebra(*data)
        triality = []
        for labels,size in algebra.irreps(816):
            weights = algebra.character(labels)
            algebra.check(weights,size)
            if algebra.name=='D4' and size in (8,28):
                values = [sum(count*dot(weight,row)**4 for weight,count in weights.items()) for row in algebra.rows]
                for probe in ((1,2,3,4),(1,2,4,3)):
                    direction,norm = algebra.direction(probe)
                    values.append(Ratio(sum(count*dot(weight,direction)**4 for weight,count in weights.items()),norm**2))
                if size==8: triality.append([values[0],*values[-2:]])
                else: assert values[-2:]==[12,12]
            totals[data[0][0]] += 1
        if algebra.name=='D4': assert sp.Matrix(triality).rank()==3
    assert totals == dict(A=1728, B=136, C=196, D=157, E=11, F=4, G=15)
    assert len(list(families())) == 195
    return dict(types=195, dimension_limit=816, irreps=sum(totals.values()), by_family=dict(totals), triality_rank=3)


MODEL_NAMES = 'I II III IV V VI VII VIII IX X XI'.split()
MODEL_FIELDS = 'K, types, twice x, heights, matter rows (twice multiplicity, dimensions...)'
models = [
    (33,'E7 E8 C2',[-3,6,27],[1,2,1],[(1,1,248,4),(1,56,1,5)]),
    (15,'A5 C2 F4 E6',[3,9,-3,6],[1,1,1,2],[(1,1,4,1,78),(1,1,4,26,1),(2,6,1,1,27),(1,20,5,1,1)]),
    (48,'E8 A17',[-12,12],[1,1],[(2,1,816)]),
    (12,'A1 D5 D7',[32,-4,12],[3,1,3],[(1,2,1,364),(1,4,10,1)]),
    (14,'A1 B7 C5',[52,2,2],[4,2,1],[(1,1,1,110),(1,2,128,1),(1,3,15,10)]),
    (4,'A2 A5',[58,4],[16,4],[(2,3,21),(2,15,15)]),
    (4,'A2 A5',[-2,16],[1,7],[(1,1,540),(2,3,6)]),
    (7,'A1 B3 C5',[38,-3,9],[6,1,3],[(1,1,1,220),(1,3,1,132),(1,4,8,1)]),
    (21,'C2 C9 D6',[15,1,1],[1,1,1],[(1,1,18,12),(1,4,152,1),(1,5,1,32)]),
    (2,'A1 A2 A2',[2,18,18],[3,12,12],[(2,1,8,10),(2,1,10,8),(2,2,1,10),(2,2,10,1),(1,2,8,8)]),
    (2,'A1 A2 A2',[14,12,12],[9,9,9],[(2,2,1,10),(2,2,10,1),(3,2,8,8),(1,4,1,8),(1,4,8,1)])]


@cache
def group(name):
    return Algebra(*next(data for data in families() if data[0]==name))


@cache
def traces(name,size):
    if size==1: return (0,)*5
    alg = group(name)
    labels = next(label for label,dim in alg.irreps(size) if dim==size)
    if (name,size)==('A2',15): assert labels==(4,0)
    weights = alg.character(labels)
    index, fourth, contraction = alg.check(weights,size)
    values = []
    for seed in (1,2):
        probe,norm = alg.direction([pos**seed for pos in range(1,alg.rank+1)])
        values.append(Ratio(sum(count*dot(key,probe)**4 for key,count in weights.items()),norm**2))
    return index,fourth,contraction,*values


def check_models():
    records = []
    for number,(level,names,twice,heights,matter) in enumerate(models,1):
        groups = list(map(group,names.split()))
        assert sum(alg.dim for alg in groups)==12*level-5
        assert sum(Ratio(mult,2)*prod(sizes) for mult,*sizes in matter)==12*(level+20)
        indices = []
        cost = 0
        for pos,alg in enumerate(groups):
            coord,height = Ratio(twice[pos],2),heights[pos]
            assert 2*coord-level*height == -2*alg.dual
            adj = traces(alg.name,alg.dim)
            assert adj[:3]==(2*alg.dual,alg.dual+6,Ratio(10*alg.dual**2,alg.dim+2))
            totals = [sum(Ratio(mult*prod(sizes),2*sizes[pos])*traces(alg.name,sizes[pos])[entry]
                          for mult,*sizes in matter) for entry in range(5)]
            assert totals[0]==12*(coord+height)+2*alg.dual
            assert all(actual-base==6*coord*height for actual,base in zip(totals[1:],adj[1:]))
            indices.append(int(totals[0]))
            cost += Ratio(alg.dim*height,height+alg.dual)
        for left,right in combinations(range(len(groups)),2):
            mixed = sum(Ratio(mult*prod(sizes),2)*prod(Ratio(traces(groups[pos].name,sizes[pos])[0],sizes[pos])
                        for pos in (left,right)) for mult,*sizes in matter)
            assert 2*mixed==twice[left]*heights[right]+twice[right]*heights[left]
        assert cost<=25
        rank = sum(alg.rank for alg in groups)
        records.append(dict(model=MODEL_NAMES[number-1], K=level, Q=indices, cost=str(cost), rank=rank))
        print(f'Model {MODEL_NAMES[number-1]}: rank {rank}, cost {cost}' + (' (saturates 25)' if cost == 25 else ''))
    assert len(records) == 11 and records[2]['rank'] == 25
    assert [record['model'] for record in records if record['cost'] == '25'] == ['I', 'III', 'IV']
    return records


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--rows', action='store_true', help='print only the rank search')
    args = parser.parse_args()
    rows = list(relaxed_bounds())
    maximum = max(total for _, total, _ in rows)
    assert maximum == 45 and len(rows) == 152 and sum(total == 45 for _, total, _ in rows) == 16
    if args.rows:
        for row in rows:
            print(*row)
        print('upper bound:', maximum)
        return
    identities()
    records = check_models()
    triples = low_rank()
    assert len(triples) == 12 and all(large % 3 == 2 for _, _, large in triples)
    print('Outer triples (K,p,q):', triples)
    print('Rank bound: 45; excluded: 46–49. Checking characters...', flush=True)
    characters = check_characters()
    print('Character checks:', characters)
    result = dict(symbolic_identities=True, models=records, characters=characters,
                  outer_triples=triples, semisimple_bound=maximum, integral_bound=25,
                  excluded_ranks=list(range(maximum+1, 50)), price_scale=10**6,
                  row_fields=['K', 'rank', 'minimum_scaled_price'], rows=rows)
    path = Path(__file__).resolve().parent / 'results' / 'certificate.json'
    path.parent.mkdir(exist_ok=True)
    path.write_bytes((json.dumps(result, sort_keys=True, indent=2) + '\n').encode())
    print('PASS: results/certificate.json')


if __name__ == '__main__':
    main()
