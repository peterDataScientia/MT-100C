"""D20 optical sensitivity; vary only provisional Sb2Se3 absorption."""
import argparse
import csv
import re
import shutil
from pathlib import Path
from datetime import datetime

ROOT = Path(__file__).resolve().parents[1]
FACTORS = (1.0, 1.25, 1.5, 2.0)
BASE = 'Sb2Se3_D20_proxy.abs'

def prepare(home, factor):
    tag = 'D20_opt_' + str(factor).replace('.', 'p')
    name = tag + '.abs'
    source = ROOT / 'pilot' / 'absorption' / BASE
    lines = []
    for line in source.read_text().splitlines():
        if not line.strip() or line.lstrip().startswith('/'):
            lines.append(line)
        else:
            wl, alpha = line.split()
            lines.append(f'{wl} {float(alpha)*factor:.8e}')
    for sub in ('def', 'absorption'):
        (home / sub).mkdir(parents=True, exist_ok=True)
    (home / 'absorption' / name).write_text('\n'.join(lines)+'\n', encoding='ascii')
    shutil.copyfile(ROOT/'pilot'/'absorption'/'Spiro_transparent_proxy.abs',
                    home/'absorption'/'Spiro_transparent_proxy.abs')
    raw = (ROOT/'pilot'/'def'/'Sb2Se3_D20_pilot.def').read_bytes()
    assert raw.count(BASE.encode()) == 2
    (home/'def'/(tag+'.def')).write_bytes(raw.replace(BASE.encode(), name.encode()))
    return tag

def metrics(path):
    raw = path.read_text(errors='replace')
    result = {}
    for key, label in [('Voc_V','Voc'), ('Jsc_mA_cm2','Jsc'), ('FF_pct','FF'), ('PCE_pct','eta')]:
        m = re.search(r'^\s*'+label+r'\s*=\s*([-+0-9.eE]+)', raw, re.M|re.I)
        if m:
            result[key] = float(m.group(1))
    for line in raw.splitlines():
        p = line.split()
        if len(p) == 11:
            try:
                vals = list(map(float,p))
            except ValueError:
                continue
            if vals[0] == 0:
                result.update(Jgen_mA_cm2=vals[3], Jrec_mA_cm2=vals[2])
                break
    return result

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--prepare-only', type=Path, help='Write variants to test directory without running SCAPS')
    args = parser.parse_args()
    if args.prepare_only:
        for factor in FACTORS:
            print(prepare(args.prepare_only, factor))
        return
    import anyio
    from scaps_mcp.config import load_settings
    from scaps_mcp.runner import Runner
    s = load_settings()
    destination = ROOT / 'runs' / ('optical_sweep_' + datetime.now().strftime('%Y%m%d_%H%M%S'))
    destination.mkdir(parents=True)
    fields = ['factor','status','Voc_V','Jsc_mA_cm2','FF_pct','PCE_pct','Jgen_mA_cm2','Jrec_mA_cm2','run_id','errors']
    with (destination/'summary.csv').open('w', newline='') as handle:
        writer = csv.DictWriter(handle, fields)
        writer.writeheader()
        for factor in FACTORS:
            tag = prepare(s.home, factor)
            print(f'Running {tag} ...', flush=True)
            script = '\n'.join([
                'set quitscript.quitSCAPS','set errorhandling.overwritefile','clear all',
                f'load definitionfile {tag}.def','load spectrumfile AM1_5G 1 sun.spe',
                'clear actions','action light','action workingpoint.temperature 298.15',
                'action iv.startV 0','action iv.stopV 1.0','action iv.increment 0.01','action iv.doiv',
                'action qe.startlambda 300','action qe.stoplambda 1100','action qe.increment 10','action qe.doqe',
                'calculate singleshot',f'save results.iv {tag}.iv',f'save results.qe {tag}.qe'])+'\n'
            (destination/(tag+'.script')).write_text(script)
            for sub, ext in [('def','.def'),('absorption','.abs')]:
                shutil.copyfile(s.home/sub/(tag+ext), destination/(tag+ext))
            row = {'factor':factor,'status':'failed'}
            try:
                out = anyio.run(Runner(s).run, script, [tag+'.iv',tag+'.qe'])
                row.update(run_id=out.run_id,errors=str(out.errors))
                for name, path in out.files.items():
                    shutil.copyfile(path, destination/name)
                if not out.timed_out and not out.errors and all((destination/(tag+ext)).is_file() for ext in ('.iv','.qe')):
                    row.update(metrics(destination/(tag+'.iv')))
                    row['status'] = 'ok' if all(k in row for k in fields[2:8]) else 'incomplete_metrics'
            except Exception as exc:
                row['errors'] = repr(exc)
            writer.writerow(row)
            handle.flush()
            print(row, flush=True)
    print('RESULTS:', destination)
    print((destination/'summary.csv').read_text())

if __name__ == '__main__':
    main()
