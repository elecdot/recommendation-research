"""Compare the actual published PyTorch scorer with both native row formats."""

import json
import types

import numpy as np
from scipy import sparse
import torch

from codec import HEADER
import nativecode
from published import REVISION,SOURCE_HASH,gathered_id,published_module,selected_mix
from records import RESULTS
from train import torch_graph


def main():
    rng=np.random.default_rng(645); torch.manual_seed(645)
    fit=sparse.csr_matrix(rng.random((13,311))<0.07,dtype=np.float32)
    graph=torch_graph(fit,"cpu")
    class Dataset:
        def get_num_users(self):return 13
        def get_num_items(self):return 311
        def load_sparse_graph(self):return graph
    checks=[]
    for dim in (32,96):
        args=types.SimpleNamespace(dim=dim,layers=2,R=9,N=5,lmd2=.1,compute_rank=1,reg=.01)
        source=published_module(args,"cpu")
        class Student(source.BiGeaR):
            def get_tch_rank(self):
                return torch.randint(311,(13,9,3)),None,torch.randint(311,(13,5,3))
        student=Student(Dataset())
        with torch.no_grad():
            u,i,_,_=student.aggregate_embed_std()
            qb,ib=nativecode.natives(u.numpy()),nativecode.natives(i.numpy())
            direct=student.get_scores(torch.arange(13)).numpy()
        rate=qb.shape[1];worst=0.;order_diff=0
        ids=np.sort(rng.choice(311,256,replace=False)).astype("<u4")
        for n in range(13):
            packet=b"".join((HEADER.pack(b"BGR1",256,dim,3,0,rate,0,0),ids.tobytes(),qb[n].tobytes(),ib[ids].tobytes()))
            parsed,s=nativecode.decode_block(packet)
            assert len(packet)==16+rate+256*(4+rate)
            np.testing.assert_array_equal(parsed,ids);np.testing.assert_allclose(s,direct[n,ids],rtol=3e-5,atol=3e-5)
            worst=max(worst,float(np.max(abs(s-direct[n,ids]))))
            order_diff+=int(np.any(np.argsort(-s,kind="stable")[:10]!=np.argsort(-direct[n,ids],kind="stable")[:10]))
        eu=torch.randn(13,3*dim,requires_grad=True);ei=torch.randn(311,3*dim,requires_grad=True)
        ids_t=torch.tensor([2,2,5,8])
        old=source.BiGeaR._ID_loss(student,ids_t,eu,ei);new=gathered_id(student,ids_t,eu,ei)
        diff=float(abs(old-new).max().detach())
        ga=torch.autograd.grad(old.sum(),(eu,ei));gb=torch.autograd.grad(new.sum(),(eu,ei))
        gd=max(float(abs(x-y).max()) for x,y in zip(ga,gb))
        torch.testing.assert_close(old,new,atol=2e-6,rtol=2e-5)
        for x,y in zip(ga,gb):torch.testing.assert_close(x,y,atol=2e-6,rtol=2e-5)
        us=eu.reshape(13,3,dim);it=ei.reshape(311,3,dim);neg=torch.arange(16).reshape(4,4);pos=torch.arange(4)
        torch.manual_seed(77);a=source.BiGeaR.negative_synthesizing(student,us,it,ids_t,neg,pos)
        torch.manual_seed(77);b=selected_mix(us,it,ids_t,neg,pos,.01)
        torch.testing.assert_close(a,b)
        checks.append(dict(width=dim,bytes=16+rate+256*(4+rate),queries=13,max_score_error=worst,
                           changed_ordered_top10=order_diff,distillation_value_error=diff,distillation_gradient_error=gd))
    out=dict(author_revision=REVISION,model_sha256=SOURCE_HASH,device="CPU",checks=checks)
    RESULTS.mkdir(parents=True,exist_ok=True)
    (RESULTS/"reference-kernel-check.json").write_text(json.dumps(out,indent=2)+"\n")
    print(json.dumps(out),flush=True)


if __name__=="__main__": main()
