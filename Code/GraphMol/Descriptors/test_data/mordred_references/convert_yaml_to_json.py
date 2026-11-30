"""Regenerate the JSON copies of the mordred reference YAML files.

The tests read the .json files so they run without PyYAML. The .yaml files are
kept as the original mordred references. After editing a .yaml file, rerun

    python convert_yaml_to_json.py

from this directory (this script, unlike the tests, needs PyYAML).
"""
import json, math, pathlib, sys, yaml
def eq(a,b):
    if isinstance(a,float) and isinstance(b,float) and math.isnan(a) and math.isnan(b): return True
    if type(a)!=type(b): return False
    if isinstance(a,dict): return a.keys()==b.keys() and all(eq(a[k],b[k]) for k in a)
    if isinstance(a,list): return len(a)==len(b) and all(eq(x,y) for x,y in zip(a,b))
    return a==b
def dump(o, ind=0):
    pad=" "*ind
    if isinstance(o,list) and all(not isinstance(x,(list,dict)) for x in o):
        return json.dumps(o, ensure_ascii=False)
    if isinstance(o,list):
        return "[\n"+",\n".join(pad+"  "+dump(x,ind+2) for x in o)+"\n"+pad+"]"
    if isinstance(o,dict):
        return "{\n"+",\n".join(pad+"  "+json.dumps(str(k) if not isinstance(k,str) else k, ensure_ascii=False)+": "+dump(v,ind+2) for k,v in o.items())+"\n"+pad+"}"
    return json.dumps(o, ensure_ascii=False)
root = pathlib.Path(sys.argv[1] if len(sys.argv) > 1 else pathlib.Path(__file__).parent)
for p in sorted(root.rglob("*.yaml")):
    data=yaml.safe_load(p.read_text(encoding="utf-8"))
    out=p.with_suffix(".json")
    out.write_text(dump(data)+"\n", encoding="utf-8")
    back=json.loads(out.read_text(encoding="utf-8"))
    assert eq(data,back), p
    print("ok", p.relative_to(root))
