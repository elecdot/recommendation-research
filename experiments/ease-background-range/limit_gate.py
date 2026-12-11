"""Flag false finite plateaus using exact ray order, before any new assessment is read."""
from workspace import HERE,OUT,SETTINGS,digest,read_json,write_json,write_rows
from screen import pick
from settings import fold_for,load_model

TOL=.0002


def main():
    checks=[];hashes={}
    for setting in SETTINGS:
        path=OUT/"screen"/setting;lock=read_json(path/"lock.json")
        cap="512" if "512" in lock["curves"] else "128"
        triggered={}
        for fam in ("degree","full"):
            ray=lock["limit_scores"]["ray"][fam];finite=lock["curve_values"]["128"][fam]
            tail=lock["curve_values"][cap][fam]
            delta=ray-finite;last_delta=ray-tail
            flagged=(lock["plateau"][fam] and delta>TOL) or last_delta>TOL
            triggered[fam]=bool(flagged)
            checks.append(dict(setting=setting,family=fam,finite_plateau=lock["plateau"][fam],
                         finite_128=finite,tail_cap=cap,finite_tail=tail,ray=ray,ray_minus_128=delta,
                         ray_minus_tail=last_delta,open_on_ray=flagged))
        sel=lock["sets"]["tail"];examined=[]
        if any(triggered.values()):
            # Keep the two previously locked finite incumbents; add both b and
            # zero at the nominated normalized direction so the full model is nested.
            sc,table,scale=load_model(setting);fold=fold_for(setting,"screen")
            rr={tuple(r) for r in sel.values()}
            for fam in triggered:
                if triggered[fam]:
                    u,v,q=lock["limits"]["ray"][fam]
                    for radius in (128,256,512,1024,2048):
                        rr|={(radius*u,radius*v,radius*q),(radius*u,radius*v,0.)}
            rr=sorted(rr)
            score=dict(zip(rr,sc.evaluate(fold,table,scale,rr,[100]).mean(0)[:,0]))
            sel=pick(score)
            examined=[dict(a=a,c=c,b=b,screen_ndcg100=score[a,c,b]) for a,c,b in rr]
        target=path/"ray-gate.json"
        write_json(target,dict(setting=setting,source_lock=digest(path/"lock.json"),
                   triggered=triggered,selected=sel,probed=examined))
        hashes[setting]=digest(target)
    write_rows(OUT/"screen/ray-gate.csv",checks)
    write_json(OUT/"screen/ray-manifest.json",dict(code=digest(HERE/"limit_gate.py"),files=hashes,
               table=digest(OUT/"screen/ray-gate.csv")))
    print(sum(r["open_on_ray"] for r in checks),"of",len(checks),"families needed a ray probe")


if __name__=="__main__":main()
