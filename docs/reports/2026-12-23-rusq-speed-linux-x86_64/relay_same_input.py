import importlib.util,sys,numpy as np,stim,rusq,relay_bp
from scipy.sparse import csr_matrix
def load(n):
    s=importlib.util.spec_from_file_location(n,f'/HOME/qec/rusq/benchmarks/{n}/compare.py'); m=importlib.util.module_from_spec(s); s.loader.exec_module(m); return m
R=load('relay'); B=load('bposd')
def go(name,c,shots):
    dets,obs=c.compile_detector_sampler(seed=4).sample(shots,separate_observables=True)
    text=str(c.detector_error_model(flatten_loops=True))
    def ref(dem):
        cols,co,pr=R.dem_matrices(dem); h=np.zeros((c.num_detectors,len(cols)),np.uint8); a=np.zeros((c.num_observables,len(cols)),np.uint8)
        for j,r in enumerate(cols):
            h[r,j]=1
            for k in range(c.num_observables): a[k,j]=co[j]>>k&1
        d=relay_bp.RelayDecoderF64(csr_matrix(h),error_priors=np.array(pr),gamma0=0.1,pre_iter=R.PRE,num_sets=R.SETS,set_max_iter=R.SET_ITER,stop_nconv=R.NCONV)
        return relay_bp.ObservableDecoderRunner(d,csr_matrix(a)).decode_observables_batch(dets.astype(np.uint8),parallel=True).astype(bool)
    o=dict(gamma0=0.1,pre_iter=R.PRE,num_sets=R.SETS,set_max_iter=R.SET_ITER,stop_nconv=R.NCONV)
    r_full=ref(c.detector_error_model(flatten_loops=True)); r_txt=ref(stim.DetectorErrorModel(text))
    mine=np.asarray(rusq.RelayBpDecoder(text,**o).decode_batch(dets)).astype(bool)
    f=lambda x,y:int(np.any(x!=y,axis=1).sum())
    print(name,shots,"shots | relay-bp full vs its own text:",f(r_full,r_txt),"| Rusq vs relay-bp, same text:",f(mine,r_txt),"| errors",f(r_txt,obs),f(mine,obs),flush=True)
go("surface d=7 p=0.004",R.surface(7,0.004),3000)
go("BB72 r=6 p=0.003",R.bb("bb72",6,0.003),2000)
