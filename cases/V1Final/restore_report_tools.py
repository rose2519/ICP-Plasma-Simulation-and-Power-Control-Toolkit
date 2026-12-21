"""Restore report analysis paths without replacing differing existing files."""
from pathlib import Path
import hashlib,json,shutil
HERE=Path(__file__).resolve().parent;REPO=HERE.parents[1]
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def main():
    manifest=json.loads((HERE/'analysis_manifest.json').read_text(encoding='utf8'))
    copied=0
    for row in manifest['files']:
        source=(HERE/row['snapshot']).resolve();destination=(REPO/row['restore']).resolve()
        assert source.is_relative_to(REPO) and destination.is_relative_to(REPO)
        assert sha(source)==row['sha256'],f'Snapshot hash mismatch: {source}'
        if destination.exists():
            assert sha(destination)==row['sha256'],f'Preserving differing existing file: {destination}'
        else:
            destination.parent.mkdir(parents=True,exist_ok=True);shutil.copyfile(source,destination);copied+=1
    print('Analysis restore complete; copied',copied,'files. Native Fluent fields remain required; see field_sources.csv.')
if __name__=='__main__':main()
