#!/usr/bin/env python3
"""Run a command and report the peak memory of its whole process tree (macOS).

Every INTERVAL seconds it finds the command's process and all descendants
(forked future workers included) and records:
  - rss_sum: the sum of their resident set sizes, as Snakemake's benchmarks
    and most tools report. Forked workers share copy-on-write pages with the
    parent, which this counts once per process.
  - footprint: macOS `footprint`'s "Summary Footprint" for the set of
    processes, which counts shared memory once: the memory the tree really
    takes from the machine.
  - max_proc_footprint: the largest single process's footprint.
  - n_procs: the number of processes.
Peaks between samples are missed, so the footprint numbers are lower bounds.

Usage: measure_tree.py INTERVAL OUT.tsv LABEL -- command [args...]
Writes one line of peaks, starting with LABEL, to OUT.tsv (with a header if new) and passes the
command's exit status through.
"""
import os, re, subprocess, sys, time

UNITS = {'B': 1 / 2**20, 'KB': 1 / 1024, 'MB': 1, 'GB': 1024}


def to_mb(num, unit):
    return float(num) * UNITS[unit]


def tree(root):
    out = subprocess.run(['ps', '-axo', 'pid=,ppid=,rss='], capture_output=True, text=True).stdout
    kids, rss = {}, {}
    for line in out.split('\n'):
        f = line.split()
        if len(f) == 3:
            pid, ppid, r = map(int, f)
            kids.setdefault(ppid, []).append(pid)
            rss[pid] = r / 1024  # KB -> MB
    pids, todo = [], [root]
    while todo:
        p = todo.pop()
        if p in rss:
            pids.append(p)
        todo.extend(kids.get(p, []))
    return pids, sum(rss[p] for p in pids)


def footprints(pids):
    args = ['footprint']
    for p in pids:
        args += ['-p', str(p)]
    out = subprocess.run(args, capture_output=True, text=True).stdout
    per = [to_mb(n, u) for n, u in re.findall(r'\]: [^\n]*?Footprint: ([\d.]+) (B|KB|MB|GB)', out)]
    m = re.search(r'Summary Footprint: ([\d.]+) (B|KB|MB|GB)', out)
    total = to_mb(*m.groups()) if m else (per[0] if len(per) == 1 else float('nan'))
    return total, max(per) if per else float('nan')


def main():
    interval, out_tsv, label = float(sys.argv[1]), sys.argv[2], sys.argv[3]
    cmd = sys.argv[sys.argv.index('--') + 1:]
    t0 = time.time()
    proc = subprocess.Popen(cmd)
    peak = dict(rss_sum_mb=0.0, footprint_mb=0.0, max_proc_footprint_mb=0.0, n_procs=0)
    while proc.poll() is None:
        pids, rss_sum = tree(proc.pid)
        if pids:
            total, biggest = footprints(pids)
            peak['rss_sum_mb'] = max(peak['rss_sum_mb'], rss_sum)
            if total == total:  # not NaN
                peak['footprint_mb'] = max(peak['footprint_mb'], total)
                peak['max_proc_footprint_mb'] = max(peak['max_proc_footprint_mb'], biggest)
            peak['n_procs'] = max(peak['n_procs'], len(pids))
        time.sleep(interval)
    status = proc.wait()
    new = not os.path.exists(out_tsv)
    with open(out_tsv, 'a') as f:
        if new:
            f.write('\t'.join(['label', 'elapsed_s', 'status'] + list(peak)) + '\n')
        f.write('\t'.join([label, '%.1f' % (time.time() - t0), str(status)] +
                          ['%.0f' % v for v in peak.values()]) + '\n')
    sys.exit(status)


if __name__ == '__main__':
    main()
