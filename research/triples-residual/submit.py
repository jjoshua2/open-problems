#!/usr/bin/env python3
"""Open only the checked, still-current release PRs. Default is read-only."""
import argparse,json,subprocess,urllib.request,sys
from pathlib import Path
HERE=Path(__file__).resolve().parent
UP="quantum-many-body-leaderboard/open-problems"
FORK="jjoshua2/open-problems"
def gh(*args):
    return subprocess.check_output(["gh","api",*args],text=True)
def main():
    parser=argparse.ArgumentParser()
    parser.add_argument("--submit",action="store_true",help="create the checked cross-fork PRs")
    parser.add_argument("--parent",help="limit to one original PR number")
    flags=parser.parse_args()
    plans=json.loads((HERE/"submissions.json").read_text())
    if flags.parent and flags.parent not in plans:parser.error("parent absent from the verified submission list")
    url="https://qmbl.org/api/open-problems.json"
    live=json.load(urllib.request.urlopen(url,timeout=60))
    targets={x["instance_id"]:x["best_variational"] for x in live["targets"]}
    for ident,r in plans.items():
        if flags.parent and flags.parent!=ident:continue
        head="jjoshua2:"+r["branch"]
        old=json.loads(gh("repos/"+UP+"/pulls","-X","GET","-f","state=all","-f","head="+head))
        if old:
            print(ident,"PR already exists",old[0]["html_url"])
            continue
        branch=json.loads(gh("repos/"+FORK+"/git/ref/heads/"+r["branch"]))
        if branch["object"]["sha"]!=r["sha"]:sys.exit("Submission branch changed for "+ident)
        diff=json.loads(gh("repos/"+UP+"/compare/main..."+head))
        if diff["ahead_by"]!=1 or {f["filename"] for f in diff["files"]}!={r["prefix"]+s for s in ("README.md","metadata.yaml","log.txt")}:
            sys.exit("Recheck changed paths for "+ident)
        target=targets[r["instance"]]
        if target["energy_per_site"]!=r["target"] or target["sigma_per_site"]!=r["target_se"]:
            sys.exit("The target changed for "+ident)
        print(ident,r["title"],r["sha"])
        if flags.submit:
            pr=json.loads(gh("repos/"+UP+"/pulls","-X","POST","-f","base=main","-f","head="+head,
               "-f","title="+r["title"],"-f","body="+r["body"],"-F","maintainer_can_modify=false"))
            print(pr["html_url"])
if __name__=="__main__":main()
