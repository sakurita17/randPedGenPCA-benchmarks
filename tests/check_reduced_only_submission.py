"""Guard against accidentally reintroducing the full solver in submission."""
from pathlib import Path
import os, subprocess, tempfile
source=Path(__file__).resolve().parents[1]/'validation/eddie_reduced/submit.sh'
with tempfile.TemporaryDirectory(prefix='reduced_submit_') as tmp:
 p=Path(tmp); (p/'source_manifest.csv').write_text('file,md5\n'); (p/'bin').mkdir()
 log=p/'calls';log.write_text('')
 q=p/'bin/qsub';q.write_text('#!/bin/bash\nprintf "%s\\n" "$*" >> "$LOG"\nn=$(wc -l < "$LOG")\necho $((900000+n))\n');q.chmod(0o700)
 q=p/'bin/qstat';q.write_text('#!/bin/bash\nif [[ "$ACTIVE" == 1 ]]; then echo "62295538 0 pedR user r"; fi\n');q.chmod(0o700)
 env=dict(os.environ,PATH=str(p/'bin')+os.pathsep+os.environ['PATH'],LOG=str(log),ACTIVE='1')
 run=lambda:subprocess.run(['bash',str(source)],cwd=p,env=env,capture_output=True,text=True)
 assert run().returncode!=0 and not (p/'submitted').exists()
 env['ACTIVE']='0'
 r=run(); assert r.returncode==0,r.stderr
 calls=log.read_text().splitlines();assert len(calls)==8
 for i,n in enumerate([250000,500000,750000,1000000]):
  fit,summary=calls[i*2:i*2+2]
  assert '-t 1-5 -tc 1' in fit and f'job.sh fit {n}' in fit
  assert 'h_rss=64G' in fit and 'h_rss=4G' in summary
  assert f'-hold_jid {900001+i*2}' in summary
  if i: assert f'-hold_jid {900000+i*2}' in fit
 assert run().returncode!=0 and len(log.read_text().splitlines())==8
print('PASS: four reduced-only five-task arrays, sequential summaries, RSS requests, active-old-job and duplicate guards; no real qsub.')
