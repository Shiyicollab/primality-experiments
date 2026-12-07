"""Package sources, exact data and reports without local binary dependencies."""
import hashlib
import json
import os
from pathlib import Path
import zipfile

ROOT=Path(__file__).resolve().parent


def main():
    verification=json.loads((ROOT/'data'/'verification.json').read_text())
    assert verification['status']=='PASS'
    assert verification['counts']['inputs_rechecked']==30239
    for name in ('experiment_report_zh','experimental_section_standalone','large_all'):
        assert (ROOT/'report'/(name+'.pdf')).is_file()
    for name,item in verification['files'].items():
        assert hashlib.sha256((ROOT/'data'/name).read_bytes()).hexdigest()==item['sha256']
    excluded={'.aux','.out','.pyc'}
    files=[]
    for directory,dirs,names in os.walk(ROOT):
        dirs[:]=[d for d in dirs if d not in ('_deps','__pycache__')]
        for name in names:
            p=Path(directory)/name
            if p.suffix in excluded or (p.suffix=='.log' and p.parent.name=='report') or name=='MANIFEST.sha256':
                continue
            files.append(p)
    files.sort()
    manifest=ROOT/'MANIFEST.sha256'
    manifest.write_text(''.join(hashlib.sha256(p.read_bytes()).hexdigest()+'  '
                               +p.relative_to(ROOT).as_posix()+'\n' for p in files),encoding='utf-8')
    files.append(manifest)
    archive=ROOT.parent/(ROOT.name+'.zip')
    with zipfile.ZipFile(archive,'w',zipfile.ZIP_DEFLATED,compresslevel=9) as z:
        for p in files:
            z.write(p,p.relative_to(ROOT.parent).as_posix())
    with zipfile.ZipFile(archive) as z:
        assert z.testzip() is None
    print(json.dumps({'archive':str(archive),'files':len(files),'bytes':archive.stat().st_size,
                      'sha256':hashlib.sha256(archive.read_bytes()).hexdigest()},indent=2))


if __name__=='__main__':
    main()
