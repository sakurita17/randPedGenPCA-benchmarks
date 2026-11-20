"""Test submission safeguards and synthetic profile parsing; no HPC calls."""
from pathlib import Path
import tempfile,shutil,hashlib,os,subprocess,csv
repo=Path(__file__).resolve().parents[1]
with tempfile.TemporaryDirectory(prefix='profile1m_check_') as tmp:
 root=Path(tmp);scripts=root/'validation/eddie_profile_1m';scripts.mkdir(parents=True)
 for name in ('job.sh','submit.sh'):shutil.copyfile(repo/'validation/eddie_profile_1m'/name,scripts/name)
 job=(scripts/'job.sh').read_text()
 assert 'h_rss=64G' in job and 'h_rt=08:00:00' in job
 assert '1000000 reduced' in job and '28200' in job and 'R_LIBS_USER=' in job
 (root/'SHA256SUMS.txt').write_text(hashlib.sha256((scripts/'job.sh').read_bytes()).hexdigest()+'  validation/eddie_profile_1m/job.sh\n')
 binary=root/'bin';binary.mkdir();log=root/'calls'
 q=binary/'qsub';q.write_text('#!/bin/bash\nprintf "%s\\n" "$*" >> "$LOG"\necho 900001\n');q.chmod(0o700)
 env=dict(os.environ,PATH=str(binary)+os.pathsep+os.environ['PATH'],LOG=str(log))
 run=lambda:subprocess.run(['bash',str(scripts/'submit.sh')],cwd=root,env=env,capture_output=True,text=True)
 assert run().returncode==0
 assert log.read_text().count('\n')==1
 assert (root/'submitted/job_id.txt').read_text().strip()=='900001'
 assert run().returncode!=0 and log.read_text().count('\n')==1
 (scripts/'job.sh').write_text(job+'# tampered\n')
 assert run().returncode!=0 and log.read_text().count('\n')==1
 profiles=root/'profiles';profiles.mkdir()
 (profiles/'04_Hutch_plus_plus.Rprof').write_text('sample.interval=50000\n'+('"getGx" "getHx"\n'*4))
 (profiles/'03_prepare_Masuda.Rprof').write_text('sample.interval=50000\n')
 r=subprocess.run(['Rscript','--vanilla',str(repo/'validation/eddie_profile_1m/summarise.R'),str(profiles)],capture_output=True,text=True)
 assert r.returncode==0,r.stderr
 status=list(csv.DictReader((profiles/'profile_status.csv').open()))
 assert {x['status'] for x in status}=={'NO_SAMPLES','SAMPLED'}
 c=list(csv.DictReader((profiles/'component_times.csv').open()))
 assert {'getGx','getHx'}=={x['function_name'] for x in c}
 assert all(abs(float(x['total.time'])-0.2)<1e-10 for x in c)
print('PASS: one reduced-only profile job, RSS/time/dependency paths, checksum and duplicate guards, overlapping inclusive profile times and empty-profile handling; no scheduler contacted.')
