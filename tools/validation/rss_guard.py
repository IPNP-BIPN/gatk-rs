#!/usr/bin/env python3
"""Run a command and kill its whole process tree if the tree's RSS goes past a limit.
usage: rss_guard.py <limit-GiB> <command...>   (exit 137 and a stderr line when it fires)
Polls `ps` every 0.5 s, so a burst faster than that can overshoot; it is a guard, not a quota."""
import os, signal, subprocess, sys, time

def tree_rss_kib(root):
    rows = subprocess.run(['ps', '-Ao', 'pid=,ppid=,rss='], capture_output=True, text=True).stdout.split('\n')
    kids, rss = {}, {}
    for r in rows:
        if r.strip():
            pid, ppid, kib = map(int, r.split())
            kids.setdefault(ppid, []).append(pid); rss[pid] = kib
    total, todo = 0, [root]
    while todo:
        p = todo.pop(); total += rss.get(p, 0); todo += kids.get(p, [])
    return total

limit_kib = float(sys.argv[1]) * 2**20
pr = subprocess.Popen(sys.argv[2:], start_new_session=True)
while pr.poll() is None:
    if tree_rss_kib(pr.pid) > limit_kib:
        print(f'rss_guard: tree RSS over {sys.argv[1]} GiB, killing {sys.argv[2]}', file=sys.stderr, flush=True)
        os.killpg(pr.pid, signal.SIGKILL); pr.wait(); sys.exit(137)
    time.sleep(0.5)
sys.exit(pr.returncode)
