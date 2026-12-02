"""Variable-width symmetric rows for the published two-hop reference and its fused controls."""

import numpy as np

from codec import HEADER,byte_view,from_bytes


def pack(x,bits):
    stream=((x.astype(np.uint8)[:,:,None]>>np.arange(bits,dtype=np.uint8))&1).reshape(len(x),-1)
    return np.packbits(stream,axis=1,bitorder="little")


def unpack(raw,dim,bits):
    stream=np.unpackbits(raw,axis=1,bitorder="little")[:,:dim*bits].reshape(len(raw),dim,bits)
    return np.sum(stream*(1<<np.arange(bits)),axis=2,dtype=np.int32)


def signs(x):
    scale=np.abs(x).mean(axis=1,keepdims=True)
    return np.hstack((byte_view(scale,"<f4"),pack(x>=0,1))),np.where(x>=0,scale,-scale)


def natives(states):
    n=states.shape[1]
    parts=[]
    for j in range(n):
        # The released sign-then-scale block has weight (j+1)/n on each side.
        scale=abs(states[:,j]).mean(axis=1,keepdims=True)*((j+1)/n)
        parts.append(np.hstack((byte_view(scale,"<f4"),pack(states[:,j]>=0,1))))
    return np.hstack(parts)


def fused(state,mode,rate):
    dim=state.shape[1]
    if mode==1:
        num=rate//(4+dim//8)
        residual=state.copy();pieces=[]
        for _ in range(num):
            code,decoded=signs(residual);pieces.append(code);residual-=decoded
        return np.hstack(pieces)
    bits=4 if dim==32 else 3
    groups=(rate-dim*bits//8)//2
    blocks=state.reshape(len(state),groups,-1);last=2**bits-1
    scale=np.sqrt(np.mean(blocks**2,axis=2,keepdims=True))*({3:0.29,4:0.16}[bits])
    for _ in range(6):
        levels=2*np.rint((blocks/np.maximum(scale,1e-20)+last)/2).clip(0,last)-last
        scale=np.sum(blocks*levels,axis=2,keepdims=True)/np.sum(levels**2,axis=2,keepdims=True)
    scale=scale.astype("<f2").astype(np.float32)
    idx=np.rint((blocks/np.maximum(scale,1e-20)+last)/2).clip(0,last).reshape(len(state),dim)
    return np.hstack((byte_view(scale,"<f2"),pack(idx,bits)))


def decode(raw,dim,n,mode):
    if mode==2:
        bits=4 if dim==32 else 3
        width=dim*bits//8
        scales=from_bytes(raw[:,:-width],"<f2")
        tags=2*unpack(raw[:,-width:],dim,bits)-(2**bits-1)
        return [(tags.reshape(len(raw),scales.shape[1],-1)*scales[:,:,None]).reshape(len(raw),dim)]
    pieces=[]
    for part in np.hsplit(raw,n):
        scale=from_bytes(part[:,:4],"<f4")
        pieces.append(np.where(unpack(part[:,4:],dim,1),scale,-scale))
    return [sum(pieces)] if mode==1 else pieces


def decode_block(payload):
    magic,count,dim,n,mode,rate,flags,book=HEADER.unpack_from(payload)
    if magic!=b"BGR1" or flags or book or len(payload)!=16+count*(4+rate)+rate:
        raise ValueError("published reference packet length")
    ids=np.frombuffer(payload,dtype="<u4",count=count,offset=16)
    off=16+4*count
    q=np.frombuffer(payload,dtype=np.uint8,count=rate,offset=off).reshape(1,-1)
    item=np.frombuffer(payload,dtype=np.uint8,offset=off+rate).reshape(count,rate)
    return ids,sum(i.astype(float)@u[0].astype(float) for u,i in zip(decode(q,dim,n,mode),decode(item,dim,n,mode)))


def evaluate(qrows,rows,dim,n,mode,view):
    rate=rows.shape[1]
    assert qrows.shape[1]==rate
    q=decode(qrows[view.users],dim,n,mode);items=decode(rows,dim,n,mode)
    scores=np.zeros(view.ids.shape,dtype=float)
    for u,i in zip(q,items):
        table=i.astype(float)
        for start in range(0,len(u),48):
            sl=slice(start,start+48)
            scores[sl]+=np.einsum("ud,uid->ui",u[sl].astype(float),table[view.ids[sl]],optimize=False)
    r=len(view.users)//2;ids=view.ids[r]
    payload=b"".join((HEADER.pack(b"BGR1",len(ids),dim,n,mode,rate,0,0),
                      ids.astype("<u4").tobytes(),qrows[view.users[r]].tobytes(),rows[ids].tobytes()))
    parsed,wire=decode_block(payload)
    np.testing.assert_array_equal(parsed,ids);np.testing.assert_allclose(wire,scores[r],rtol=1e-10,atol=1e-10)
    return view.metrics(scores),len(payload)
