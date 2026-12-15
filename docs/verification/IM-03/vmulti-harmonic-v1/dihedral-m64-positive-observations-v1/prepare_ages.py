from pathlib import Path
import importlib.util,json,sys
path=Path(sys.argv[1])/"docs/verification/IM-03/vmulti-harmonic-v1/reference.py"
spec=importlib.util.spec_from_file_location("independent",path)
mod=importlib.util.module_from_spec(spec)
spec.loader.exec_module(mod)
w,q,*_=mod.received_context(5,64,128)
base=mod.age_partition(q,w)
starts=mod.subdivide(base,2)[:-1]
out=Path(sys.argv[2])
(out/"ages.txt").write_text("\n".join(format(t,".17g") for t in starts)+"\n")
print(json.dumps({"age_base_intervals":len(base)-1,"gauss16_intervals":len(starts),
                  "gauss16_samples_per_pair":16*len(starts),
                  "physical_pairs":16384*256,
                  "full_product_sample_count":16*len(starts)*16384*256}))
