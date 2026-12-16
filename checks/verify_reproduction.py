from argparse import ArgumentParser
from hashlib import file_digest
from pathlib import Path
from subprocess import run
from shutil import copyfile
from tempfile import TemporaryDirectory
import csv
import json
import sys

ROOT = Path(__file__).resolve().parent
F4 = ROOT / 'Independent_Reproduction/unpacked/Source_Data_MainFigures1-6_20261120/Figure4/data'
DRAW = ROOT / 'Independent_Reproduction/archive_additions/B2_coupling_null_replayed.tsv'

def verify_manifest():
    with (ROOT/'FILE_SHA256.tsv').open(encoding='utf-8',newline='') as handle:
        records = list(csv.DictReader(handle,delimiter='\t'))
    names = {item['file'] for item in records}
    assert len(records)==len(names)
    actual={q.relative_to(ROOT).as_posix() for q in ROOT.rglob('*') if q.is_file()}
    assert names==actual-{'FILE_SHA256.tsv'},(names-actual,actual-names)
    for item in records:
        path=ROOT/item['file']
        assert path.is_file() and path.resolve().is_relative_to(ROOT)
        with path.open('rb') as payload:
            assert file_digest(payload,'sha256').hexdigest()==item['sha256'],path.name
        assert path.stat().st_size==int(item['bytes']),path.name
    return len(records)

def main():
    parser=ArgumentParser(description='Verify the Paper 2 peer-review attachment from frozen outputs.')
    parser.add_argument('--rscript',required=True,help='Path to Rscript (verified using R 4.5.3).')
    parser.add_argument('--report',required=True,type=Path,help='Path outside the extracted package.')
    args=parser.parse_args()
    out=args.report.resolve()
    assert not out.is_relative_to(ROOT),'Choose a report path outside the extracted package.'
    count=verify_manifest()
    with TemporaryDirectory(prefix='p2_check_') as tmp:
        job=Path(tmp)
        # Relative arguments keep R's Windows launcher independent of path encoding.
        copyfile(ROOT/'scripts/replay_oct.R',job/'replay_oct.R')
        for name in ('consensus_coupling_matrix.tsv','validation_matrix_GSE318562_OCT.tsv',
                     'B2_coupling_similarity_null.tsv'):
            copyfile(F4/name,job/name)
        run([args.rscript,'--vanilla','replay_oct.R','.','B2.tsv'],cwd=job,check=True)
        assert (job/'B2.tsv').read_bytes()==DRAW.read_bytes(),'OCT 1,000-draw replay differed from supplied result'
        results=job/'target_checks.json'
        run([sys.executable,'-E','-B',str(ROOT/'scripts/check_targets.py'),str(ROOT),str(results)],check=True)
        payload=json.loads(results.read_text(encoding='utf-8'))
    payload['package']={'status':'PASS','verified_files':count,
                        'oct_replay':'1,000 rows and sampled label sequences are byte-identical to package',
                        'model_refitted':False,'historical_data_overwritten':False}
    with out.open('x',encoding='utf-8') as handle:
        json.dump(payload,handle,indent=2,ensure_ascii=False)
    print(f'PASS: {count} manifest entries and four numerical checks at the levels specified in README.md.')

if __name__=='__main__':
    main()



