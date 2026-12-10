import json
import sys

import numpy as np


def all_parent_keys(n):
    """Every tree's sequence of merging two active branches, in rank order."""
    keys = np.zeros(1, dtype=np.uint64)
    active = np.arange(n, dtype=np.uint8)[None,:]
    for k in range(n, 1, -1):
        rank = 2*n-k
        a, b = np.triu_indices(k, 1)
        remaining = np.array([[j for j in range(k) if j != l and j != r]
                              for l, r in zip(a, b)], dtype=np.intp)
        keys = (keys[:, None]
                | (np.uint64(rank) << (4*active[:, a].astype(np.uint64)))
                | (np.uint64(rank) << (4*active[:, b].astype(np.uint64)))).reshape(-1)
        new_active = np.empty((active.shape[0], len(a), k-1), np.uint8)
        new_active[:, :, :-1] = active[:, remaining]
        new_active[:, :, -1] = rank
        active = new_active.reshape(-1, k-1)
    return np.sort(keys)


def graph(n):
    keys = all_parent_keys(n)
    N = len(keys)
    assert N == np.prod([k*(k-1)//2 for k in range(2,n+1)])
    assert (keys[:-1] < keys[1:]).all()
    deg = (n-1)*(n-2)
    root = 2*n-2
    adj = np.empty((N, deg), dtype=np.int32)
    reps = []
    for j in range(0,N,32768):
        ks=keys[j:j+32768]
        shift=np.arange(root,dtype=np.uint64)*4
        p=((ks[:,None]>>shift)&15).astype(np.uint8)
        reps.extend(j+np.flatnonzero((p[:,1:n]>=p[:,:n-1]).all(axis=1)))
        pos=0
        axis=np.arange(len(ks))
        for v in range(n,root):
            kids=np.nonzero(p[:,:v]==v)[1].reshape(len(ks),2)
            above=np.nonzero(p[:,:v]>v)[1].reshape(len(ks),root-v)
            assert np.all(p[axis[:,None],kids]==v)
            # Parent of v and parent of the target can coincide; original
            # target, v and promoted child remain three distinct nodes.
            vs=np.uint64(4*v)
            cs=(4*above).astype(np.uint64)
            vp=p[:,v].astype(np.uint64)
            cp=p[axis[:,None],above].astype(np.uint64)
            halfway=ks[:,None] ^ ((cp ^ vp[:,None])<<vs) ^ ((cp ^ np.uint64(v))<<cs)
            for b in kids.T:
                ns=halfway ^ ((vp ^ np.uint64(v))<<(4*b.astype(np.uint64)))[:,None]
                loc=keys.searchsorted(ns)
                assert (loc<N).all() and np.array_equal(keys[loc],ns)
                d=above.shape[1]
                adj[j:j+len(ks),pos:pos+d]=loc
                pos+=d
        assert pos==deg
    adj.sort(axis=1)
    if deg:
        assert (adj[:,1:]>adj[:,:-1]).all()
    assert len(reps)==(0,1,1,1,2,5,16,61,272)[n]
    return keys,adj,reps


def eccentricity(adj, s):
    N=len(adj)
    visited=np.zeros(N,dtype=bool)
    visited[s]=True
    nxt=visited.copy()
    frontier=np.array([s],dtype=np.int32)
    count=1
    distance=0
    while count < N:
        # A round marks every successor (duplicates are all writes of True).
        # Batch to keep ndarray gather temporaries small.
        for j in range(0,len(frontier),65536):
            nxt[adj[frontier[j:j+65536]]]=True
        frontier=np.flatnonzero(nxt & ~visited)
        assert len(frontier)
        visited[frontier]=True
        count+=len(frontier)
        distance+=1
    return distance,int(frontier[-1])


def diameter(n):
    keys,adj,reps=graph(n)
    worst=0
    for s in reps:
        dist,t=eccentricity(adj,s)
        if dist>worst:
            worst=dist
            print(f'n={n} distance {dist} from 0x{keys[s]:x} to 0x{keys[t]:x}', flush=True)
    return worst


if __name__ == '__main__':
    n=int(sys.argv[1]) if len(sys.argv)>1 else 8
    assert 2<=n<=8
    for k in range(2,n):
        assert diameter(k)==3*(k-2)//2
    result=diameter(n)
    print(json.dumps({'interval':[str(result),str(result)]}))
