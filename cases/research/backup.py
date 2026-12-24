"""Copy selected ICP evidence to a new backup directory and verify every byte."""
import argparse
import json
from pathlib import Path
import shutil
import sys

sys.path.insert(0,str(Path(__file__).resolve().parent))
from workflow import ROOT,HERE,digest,read_json

RESEARCH=ROOT.parent


def inventory():
    sources=set()
    for rel in ("docs/CURRENT_STATUS.md","docs/RESEARCH_WORKFLOW.md","docs/RUNS.md","AGENTS.md"):
        sources.add(ROOT/rel)
    for directory in (HERE,ROOT/"v1/Closeout20261223",ROOT/"agent-kb/agent",ROOT/"agent-kb/notes",
                      ROOT/"agent-kb/params",RESEARCH/"文献/12复现"):
        for path in directory.rglob("*"):
            relative=path.relative_to(directory)
            if path.is_file() and not path.is_symlink() and not any(
                name in {"__pycache__", "local", ".git", ".obsidian"} for name in relative.parts
            ):
                sources.add(path)
    for record in (HERE/"legacy").glob("*.json"):
        run=read_json(record)
        sources.update(ROOT/path for path in run["checkpoint"].get("sha256",{}))
    for run_dir in ("v1/experiments/Slot17/S01_direct_fail","v1/experiments/Slot17/S01_100_cfl05_fail",
                    "v1/experiments/Slot17/S01_100_cfl2_fail"):
        base=ROOT/run_dir
        sources.update(p for p in base.iterdir() if p.is_file() and
                       (p.name.endswith((".cas.h5",".dat.h5",".trn")) or
                        p.name in {"commits.csv","balances.jsonl","readback.json","main_udf.c","air_property_0_1atm.c"}))
    sources.update((ROOT/"v1/1.7/06_ANALYSIS/evidence").glob("*.json"))
    for path in sources:
        if not path.is_file() or not path.resolve().is_relative_to(RESEARCH):
            raise ValueError(f"Missing or external source file: {path}")
    return sorted(sources)


def verify(directory):
    entries=read_json(directory/"SHA256.json")
    for name,expected in entries.items():
        target=(directory/name).resolve()
        if not target.is_relative_to(directory) or digest(target)!=expected:
            raise ValueError(f"Restore check failed: {name}")
    return len(entries)


def main():
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument("directory",type=Path)
    action=cli.add_mutually_exclusive_group()
    action.add_argument("--copy",action="store_true")
    action.add_argument("--verify",action="store_true")
    args=cli.parse_args()
    target=args.directory.resolve()
    if args.verify:
        print(f"{verify(target)} files verified")
        return
    files=inventory()
    size=sum(f.stat().st_size for f in files)
    print(f"{len(files)} selected files, {size:,} bytes")
    if not args.copy:
        return
    if target.exists() or not target.parent.is_dir() or target.is_relative_to(ROOT):
        cli.error("Choose a new backup folder outside the live project, under an existing directory")
    if shutil.disk_usage(target.parent).free<size:
        cli.error("Insufficient space")
    target.mkdir()
    entries={}
    for source in files:
        name=source.relative_to(RESEARCH)
        out=target/name
        out.parent.mkdir(parents=True,exist_ok=True)
        shutil.copy2(source,out)
        entries[name.as_posix()]=digest(source)
        if digest(out)!=entries[name.as_posix()]:
            raise ValueError(f"Copy mismatch: {name}")
    (target/"SHA256.json").write_text(json.dumps(entries,ensure_ascii=False,indent=2)+"\n",encoding="utf8")
    print(f"{verify(target)} files verified at {target}")


if __name__=="__main__":
    main()
