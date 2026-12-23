import importlib.util,stim,numpy as np
s=importlib.util.spec_from_file_location('b','/HOME/qec/rusq/benchmarks/bposd/compare.py'); m=importlib.util.module_from_spec(s); s.loader.exec_module(m)
from ldpc.ckt_noise.dem_matrices import detector_error_model_to_check_matrices as f
c=m.color(3,3,0.004); d=c.detector_error_model(); x=f(d,allow_undecomposed_hyperedges=True)
by={}
for i in d.flattened():
    if i.type=='error':
        t=i.targets_copy(); k=tuple(sorted(a.val for a in t if a.is_relative_detector_id())); o=tuple(sorted(a.val for a in t if a.is_logical_observable_id())); by.setdefault(k,set()).add(o)
print("ldpc columns",x.check_matrix.shape[1],"| distinct detector sets",len(by),"| distinct (detectors, observables)",sum(map(len,by.values())),"| sets with both observable values",sum(len(v)>1 for v in by.values()))
