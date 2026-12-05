# python3 memmon.py <cmd...>: runs cmd, prints its output, then "TREE_PEAK_GB x" (sum RSS of process tree, polled)
import subprocess, sys, time
p = subprocess.Popen(sys.argv[1:], stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
import threading
buf = []
t = threading.Thread(target=lambda: buf.extend(p.stdout)); t.start()
peak = 0
while p.poll() is None:
    out = subprocess.run(["ps", "-A", "-o", "pid=,ppid=,rss="], capture_output=True, text=True).stdout.split("\n")
    kids, rss = {}, {}
    for l in out:
        f = l.split()
        if len(f) == 3:
            pid, pp, r = map(int, f); kids.setdefault(pp, []).append(pid); rss[pid] = r
    tot, st = 0, [p.pid]
    while st:
        x = st.pop(); tot += rss.get(x, 0); st += kids.get(x, [])
    peak = max(peak, tot)
    time.sleep(0.05)
t.join()
sys.stdout.write("".join(buf)); print("TREE_PEAK_GB %.2f" % (peak * 1024 / 1e9))
