# Grid study of the calibrated Bogach tests (pulse u0, L from cal_t<test>.json): runs each (test, dx) to t_m(4 um)+100 ns
import sys, os, json, subprocess, time
sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
import spall_calib as sc
JOBS=[('5',0.5e-6),('6',0.5e-6),('7',0.5e-6),('3',0.5e-6)]
NP=int(sys.argv[1]) if len(sys.argv)>1 else 12
# wait for running solver jobs to finish
while subprocess.run('pgrep -f nga2.dp.gnu.opt.mpi.exe',shell=True,capture_output=True).stdout.strip():
    time.sleep(20)
for test,dx in JOBS:
    h=json.load(open(sc.ROOT+'/cal_t%s.json'%test)); c=h[-1]
    tmax=c['tm']+100e-9
    d=sc.ROOT+'/grid_t%s_dx%g'%(test,dx*1e6)
    if os.path.exists(d+'/done'): continue
    os.makedirs(d,exist_ok=True)
    sc.write_input(d+'/input_test',c['u0'],c['L'],dx,tmax,'grid_t%s_dx%g'%(test,dx*1e6),nout=5e-8)
    t0=time.time(); sc.run(d,NP)
    ok='ierr' not in open(d+'/run.log').read()
    try:
        r=sc.analyze(d); msg='W0 %.2f slope %.1f Wm %.2f dW %.2f tm %.0f ns'%(r['W0'],r['slope']*1e-6,r['Wm'],r['W0']-r['Wm'],r['tm']*1e9)
    except Exception as e:
        msg='analysis failed: %s'%e
    open(d+'/done','w').write(msg+'\n')
    print('test %s dx %g um: %s, %.0f s, %s'%(test,dx*1e6,'ok' if ok else 'RELAX FAILURE',time.time()-t0,msg),flush=True)
