"""Audit ICP repositories against their current upstream refs without changing Git state."""
import argparse
import json
from pathlib import Path
import subprocess

ROOT=Path(__file__).resolve().parents[2]


def run(repo,*args):
    return subprocess.run(["git","--no-optional-locks","-C",str(repo),*args],
                          capture_output=True,text=True,encoding="utf-8",errors="replace")


def read(repo,*args):
    result=run(repo,*args)
    if result.returncode:
        raise ValueError(f"{repo.name}: git {args[0]} did not succeed")
    return result.stdout.rstrip("\r\n")


def status(repo,remote_check):
    head=read(repo,"rev-parse","HEAD")
    branch=read(repo,"branch","--show-current")
    upstream=run(repo,"rev-parse","--abbrev-ref","@{u}")
    tracked=upstream.stdout.strip() if upstream.returncode==0 else None
    changes=read(repo,"status","--porcelain=v1","--untracked-files=normal").splitlines()
    out={"repo":repo.name,"branch":branch,"head":head,"upstream":tracked,
         "changes":changes,"upstream_source":"local tracking ref"}
    if tracked:
        ahead,behind=read(repo,"rev-list","--left-right","--count","HEAD...@{u}").split()
        out.update(ahead=int(ahead),behind=int(behind))
    if remote_check and branch:
        remote=read(repo,"config",f"branch.{branch}.remote")
        if remote==".":
            raise ValueError(f"{repo.name}: upstream is a local branch")
        ref=read(repo,"config",f"branch.{branch}.merge")
        reply=read(repo,"ls-remote","--exit-code",remote,ref)
        out.update(remote_oid=reply.split("\t")[0],matches_remote=reply.split("\t")[0]==head)
    return out


def main():
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--verify-remote",action="store_true")
    args=cli.parse_args()
    try:
        print(json.dumps([status(repo,args.verify_remote) for repo in (ROOT,ROOT/"agent-kb")],
                         ensure_ascii=False,indent=2))
    except (ValueError,OSError) as exc:
        cli.exit(2,f"{exc}\n")


if __name__=="__main__":
    main()
