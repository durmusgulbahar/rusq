import sys, numpy as np, stim, rusq, relay_bp
from scipy.sparse import csr_matrix
sys.path.insert(0,__import__('os').path.expanduser('~/qec/rusq/rusq_py/tests')); sys.dont_write_bytecode=True
import test_rusq as t
opts=dict(gamma0=0.3,pre_iter=5,num_sets=12,set_max_iter=15,stop_nconv=3)
ours,theirs=t.both("surface_code:rotated_memory_z",5,5,**{k:0.008 for k in t.NOISE})
sd=theirs.detector_error_model(); rd=ours.detector_error_model()
rs=stim.DetectorErrorModel(str(rd))
def ref(dem,dets):
    cols,obs,pri=t.relay_matrices(dem)
    h=np.zeros((dem.num_detectors,len(cols)),np.uint8); a=np.zeros((1,len(cols)),np.uint8)
    for j,r in enumerate(cols): h[r,j]=1; a[0,j]=obs[j]&1
    d=relay_bp.RelayDecoderF64(csr_matrix(h),error_priors=np.array(pri),**opts)
    return relay_bp.ObservableDecoderRunner(d,csr_matrix(a)).decode_observables_batch(dets.astype(np.uint8)).astype(np.uint8),(cols,np.array(pri))
(cs,ps),(cr,pr)=ref(sd,np.zeros((1,sd.num_detectors),bool))[1],ref(rs,np.zeros((1,sd.num_detectors),bool))[1]
print("same columns",cs==cr,"| priors differing",int((ps!=pr).sum()),"of",len(ps),"| max rel",float(np.max(abs(ps-pr)/ps)))
tot=dict(as_test=0,both_stim=0,both_rusq=0,ref_stim_vs_ref_rusq=0); n=0; le=dict(rusq=0,relay_bp=0)
for seed in [4]+list(range(100,109)):
    dets,ob=theirs.compile_detector_sampler(seed=seed).sample(400,separate_observables=True); n+=400
    es,er=ref(sd,dets)[0],ref(rs,dets)[0]
    gr=rusq.RelayBpDecoder(rd,**opts).decode_batch(dets); gs=rusq.RelayBpDecoder(sd,**opts).decode_batch(dets)
    d=lambda x,y:int((np.asarray(x)!=np.asarray(y)).any(axis=1).sum())
    if seed==4: print("seed 4, as the test compares:",d(gr,es),"of 400 differ")
    for k,v in zip(tot,(d(gr,es),d(gs,es),d(gr,er),d(es,er))): tot[k]+=v
    le["rusq"]+=d(gr,ob); le["relay_bp"]+=d(es,ob)
print("shots",n,"differences",tot,"logical errors",le)
