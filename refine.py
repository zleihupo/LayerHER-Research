import subprocess,sys,os
from concurrent.futures import ThreadPoolExecutor
os.environ.update(OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='3')
def job(cmd):
    subprocess.run([sys.executable,*cmd.split()],check=True)
with ThreadPoolExecutor(3) as pool:
    list(pool.map(job,['triplet.py 2-5-0','vacancy.py 2-5-135','gaussian.py 2 H2']))
