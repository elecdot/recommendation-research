"""Screen reconstructed worlds while respecting the fit/real-screen CPU allocation."""
import time
from concurrent.futures import ProcessPoolExecutor, wait, FIRST_COMPLETED
from multiprocessing import get_context
from workspace import CACHE,OUT,REAL,SETTINGS
from resumable_screen import train_one as train


def run():
    pending={s for s in SETTINGS[3:] if not (OUT/"screen"/s/"lock.json").exists()}
    running={}
    with ProcessPoolExecutor(max_workers=3,mp_context=get_context("spawn")) as pool:
        while pending or running:
            available={s for s in SETTINGS[3:] if (CACHE/s/"bank-lock.json").exists()}
            # Original cache rebuild uses six threads. Real screens use two until the third locks.
            slots=(3 if len(available)==24 else 1)-int(not all((OUT/"screen"/s/"lock.json").exists() for s in REAL))
            while pending & available and len(running)<slots:
                s=min(pending & available);pending.remove(s);running[pool.submit(train,s)]=s
            if running:
                done,_=wait(running,timeout=15,return_when=FIRST_COMPLETED)
                for job in done:job.result();running.pop(job)
            elif pending:time.sleep(10)


if __name__=="__main__":run()
