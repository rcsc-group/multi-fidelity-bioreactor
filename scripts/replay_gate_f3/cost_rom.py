"""Core-hours of the ROM pipeline stages, from the job ids in romall.log (drv_rom_allsites.py output)."""
import subprocess

jobs = [line.split()[3:6] for line in open("romall.log") if " jobs " in line]
ids = [x for row in jobs for x in row]
out = subprocess.run(["sacct", "-j", ",".join(ids), "-X", "-n", "-P", "-o", "JobID,CPUTimeRAW"], capture_output=True,
                     text=True, check=True).stdout.split()
hours = {a.split("|")[0]: int(a.split("|")[1]) / 3600 for a in out}
for j, name in enumerate(("record", "pack", "replay")):
    v = [hours[row[j]] for row in jobs]
    print(name, len(v), "sites", round(sum(v)), "core-h")
