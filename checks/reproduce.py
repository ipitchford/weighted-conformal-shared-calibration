"""Invoke from any directory. Python 3 standard library only. Compare stdout byte for byte."""
import hashlib, subprocess, sys, time, platform
from pathlib import Path
base=Path(__file__).resolve().parent
def main():
    if not __debug__ or 'PYTHONOPTIMIZE' in __import__('os').environ: raise SystemExit('Use python3 without -O or PYTHONOPTIMIZE')
    names=['checkconst','enumerate','unweighted','referee-check','referee-mixed-ties','referee-heavy-tie','witness','profiles','continuous','interval-independent','lim-comparison','gaussian-walk','gaussian-bridge','mixed-rank-cap','two-block','mixed-overlap','mixed-diagnostic','boundary','check-width']
    print(platform.python_version(),platform.system(),platform.machine(),flush=True)
    for stem in names:
        t=time.perf_counter()
        p=subprocess.run([sys.executable,'-B',stem+'.py'],cwd=base,capture_output=True)
        destination=base/'logs'/(stem+'.txt')
        if '--record' in sys.argv and p.returncode==0:
            destination.write_bytes(p.stdout)
        match=destination.is_file() and p.stdout==destination.read_bytes()
        print(stem, 'exit',p.returncode,'seconds',round(time.perf_counter()-t,3),'stdout SHA256',hashlib.sha256(p.stdout).hexdigest(),'same',match,flush=True)
        if p.returncode or not match: raise SystemExit(p.stderr.decode() or 'Output differs')
if __name__=='__main__':main()
