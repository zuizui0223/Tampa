#!/usr/bin/env python3
"""Public EDI package audit; no raw records or contributor names exported."""
import csv,io,hashlib,json,re,urllib.request as U,urllib.parse as P,xml.etree.ElementTree as E
from pathlib import Path
O=Path("virginia_fauna_source_audit");O.mkdir(exist_ok=True)
SOURCES=[
 ("fish_2019_26","10.6073/pasta/188e00e97f00b923d0f8996f2c2afb93","knb-lter-vcr.367.12","abundance and size of seagrass-associated fishes"),
 ("invertebrates_2019_23","10.6073/pasta/4cb2d4270bff010028724cb8eb8280a2",None,"seagrass-associated invertebrates"),
 ("fish_2012_18","10.6073/pasta/b952f894474a3cde15a9ae8a76ef87f4","knb-lter-vcr.236.18","fish counts and lengths")]
HOSTS={"pasta.lternet.edu","pasta.edirepository.org","api.datacite.org","portal.edirepository.org"}
def get(url,cap=50_000_000):
    u=P.urlparse(url);assert u.scheme=="https" and u.hostname in HOSTS, (u.scheme,u.hostname)
    req=U.Request(url,headers={"User-Agent":"Seagrass research public data audit/1.0","Accept-Encoding":"identity"})
    with U.urlopen(req,timeout=90) as f:
        assert P.urlparse(f.geturl()).hostname in HOSTS
        b=f.read(cap+1)
    assert len(b)<=cap
    return b
def tag(x):return x.tag.rsplit("}",1)[-1]
def children(x,k):return [v for v in x if tag(v)==k]
def nodes(x,k):return [v for v in x.iter() if tag(v)==k]
def txt(x):return " ".join(" ".join(x.itertext()).split())
def first(x,k,default=""):
    a=nodes(x,k);return txt(a[0]) if a else default
def resolve(doi,fallback):
    try:
        x=json.loads(get("https://api.datacite.org/dois/"+P.quote(doi,safe="/"),2_000_000))["data"]["attributes"]
        assert x["doi"].lower()==doi.lower()
        m=re.search(r"knb-lter-vcr\.\d+\.\d+",x.get("url",""))
        if m:return m.group(),{"method":"DataCite DOI","url":x.get("url"),"rights":x.get("rightsList",[])}
    except Exception as e:
        if fallback:return fallback,{"method":"documented candidate; verify EML title and version","doi_lookup_error":repr(e)}
        raise
    if fallback:return fallback,{"method":"documented candidate; verify EML title and version"}
    raise ValueError("no package ID resolved")
def normalize(s):return re.sub(r"[^a-z0-9]","",s.lower())
def fields(attrs):
    groups={}
    for name in attrs:
        k=normalize(name)
        for label,pat in {
            "site":r"site|station|transect|plot|location|latitude|longitude|^lat$|^lon$|^long$|^bay$",
            "time":r"date|year|month|season|time",
            "plant":r"seagrass|eelgrass|widgeon|zostera|ruppia|shoot|canopy|blade|vegetat|plant|grass|percentcover|^cover$",
            "animal":r"fish|invertebrate|fauna|species|taxon|abundance|count|biomass|length",
            "effort":r"effort|haul|gear|net|replicate|sample|area|duration|sweep|distance|method"
        }.items():
            if re.search(pat,k):groups.setdefault(label,[]).append(name)
    return groups
def table(t,package):
    attrs=[first(a,"attributeName") for a in nodes(t,"attribute")]
    attrs=[a for a in attrs if a]
    phy=children(t,"physical");phy=phy[0] if phy else t
    detail={"entity":first(t,"entityName"),"object":first(phy,"objectName"),"declared_records":first(t,"numberOfRecords"),
            "attributes":[{"name":first(a,"attributeName"),"definition":first(a,"attributeDefinition")[:350],
                 "unit":first(a,"standardUnit") or first(a,"customUnit")} for a in nodes(t,"attribute")],
            "candidate_fields":fields(attrs)}
    urls=[txt(v) for v in nodes(phy,"url") if v.attrib.get("function","download")=="download"]
    urls=[u for u in urls if P.urlparse(u).scheme=="https" and P.urlparse(u).hostname in HOSTS and "/package/data/" in P.urlparse(u).path]
    if not urls:
        detail["status"]="no public provider data URL in EML";return detail
    raw=get(urls[0]);detail.update(bytes=len(raw),sha256=hashlib.sha256(raw).hexdigest(),url=urls[0])
    text=raw.decode("utf-8-sig",errors="strict")
    dl=first(phy,"fieldDelimiter",",")
    dl={"\\t":"\t","tab":"\t","TAB":"\t"}.get(dl,dl)
    if len(dl)!=1:dl=","
    records=list(csv.reader(io.StringIO(text),delimiter=dl))
    # Verify header by declared attribute names rather than guessing preamble length.
    candidates=[]
    normattrs=[normalize(a) for a in attrs]
    for i,row in enumerate(records[:100]):
        if attrs and len(row)==len(attrs) and [normalize(a.strip()) for a in row]==normattrs:candidates.append(i)
    if len(candidates)!=1:
        detail.update(status="retrieved; header unresolved",header_candidates=candidates,physical_header_lines=first(phy,"numHeaderLines"),parsed_csv_rows=len(records));return detail
    idx=candidates[0];header=[x.strip() for x in records[idx]]
    data=[r for r in records[idx+1:] if any(x.strip() for x in r)]
    invalid=sum(len(r)!=len(header) for r in data);good=[r for r in data if len(r)==len(header)]
    missing={"","na","n/a","nan","null","nd","none","-999","-9999"}
    keep=lambda x:x.strip().lower() not in missing
    cg=fields(header)
    detail.update(status="retrieved and header verified",header_row_zero_based=idx,rows=len(data),valid_width_rows=len(good),invalid_width_rows=invalid,
        nonmissing={k:sum(keep(r[i]) for r in good) for i,k in enumerate(header) if any(k in v for v in cg.values())})
    # Count exact candidate site/date support; no site or individual identifiers exported.
    site=next((k for k in header if normalize(k) in ("site","siteid","station","stationid","location","locationid")),None)
    date=next((k for k in header if normalize(k) in ("date","sampledate","samplingdate","eventdate")),None)
    if site and date:
        a,b=header.index(site),header.index(date)
        key=lambda r:(r[a].strip(),r[b].strip())
        detail["site_date_support"]={"site_field":site,"date_field":date,
             "sites":len({r[a].strip() for r in good if keep(r[a])}),
             "site_dates":len({key(r) for r in good if keep(r[a]) and keep(r[b])}),
             "site_dates_with_candidate_plant_field":{
                 k:len({key(r) for r in good if keep(r[a]) and keep(r[b]) and keep(r[header.index(k)])})
                 for k in cg.get("plant",[])}}
    return detail
def audit(label,doi,fallback,title):
    pkg,res=resolve(doi,fallback);scope,num,ver=pkg.split(".")
    url="https://pasta.lternet.edu/package/metadata/eml/"+"/".join((scope,num,ver))
    raw=get(url,10_000_000);root=E.fromstring(raw)
    d=next(v for v in root.iter() if tag(v)=="dataset")
    tt=first(d,"title")
    assert title in tt.lower(),(pkg,tt,title)
    assert root.attrib.get("packageId","").startswith(pkg),root.attrib.get("packageId")
    rights=" ".join(txt(v) for v in children(d,"intellectualRights"))[:5000]
    out={"doi":doi,"package_id":pkg,"resolution":res,"title":tt,"metadata_url":url,"eml_sha256":hashlib.sha256(raw).hexdigest(),
         "intellectual_rights":rights,"tables":[]}
    for t in children(d,"dataTable"):
        try:out["tables"].append(table(t,pkg))
        except Exception as e:out["tables"].append({"entity":first(t,"entityName"),"status":"table audit failed","error":repr(e)})
    out["status"]="metadata verified"
    return out
def main():
    out={}
    for s in SOURCES:
        try:out[s[0]]=audit(*s)
        except Exception as e:out[s[0]]={"doi":s[1],"status":"STOP_source_audit","error":repr(e)}
        print("VIRGINIA_SOURCE "+s[0]+" "+json.dumps(out[s[0]],ensure_ascii=False,allow_nan=False),flush=True)
    result={"sources":out,"limits":["Candidate field names and counts do not establish a compatible co-sampled quantitative habitat metric; definitions, units and site/date/effort join must be verified before ecological analysis.","No raw rows, observer values or participant identifiers exported. Missing records do not imply absence or zero.","Metadata/source audit only, no effect estimate, causal or novelty claim."]}
    (O/"results.json").write_text(json.dumps(result,indent=2,ensure_ascii=False,allow_nan=False)+"\n")
    print("VIRGINIA_JSON "+json.dumps(result,ensure_ascii=False,allow_nan=False),flush=True)
if __name__=="__main__":main()
