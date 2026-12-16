"""Phase C.4: Full 700 ns explicit-POPC GPU MD (Apo 1x100 + NGI-1 3x100 + Olaparib 3x100 ns, HMR 4 fs)."""
import ctypes, subprocess, time
from pathlib import Path

# Prevent Windows sleep / GPU idle suspend while 700 ns GPU MD is running
try:
    ctypes.windll.kernel32.SetThreadExecutionState(0x80000003)
except Exception:
    pass

ROOT = Path(r"d:\Users\31675\Desktop\铁死亡肺腺癌\LUAD_FerroAxis")
MDIR = ROOT / "data" / "md" / "stt3b_md"
LOG  = ROOT / "results" / "v3_rebuild" / "phaseC_stt3b_700ns_progress.log"
GMX  = r"D:\gromacs2025.1GPU\bin\gmx.EXE"
LOG.parent.mkdir(parents=True, exist_ok=True)

def log_msg(s: str):
    line = f"[{time.strftime('%Y-%m-%d %H:%M:%S')}] {s}"
    print(line, flush=True)
    with open(LOG, "a", encoding="utf-8") as f: f.write(line + "\n")

def run_gmx(args, cwd: Path, check=True):
    r = subprocess.run([GMX] + args, cwd=str(cwd), capture_output=True, text=True, errors="replace")
    if check and r.returncode != 0:
        raise RuntimeError(f"GMX failed ({' '.join(args[:4])}):\n{r.stderr[-1200:]}")
    return r

def run_gpu(deffnm: str, cwd: Path, resume=False):
    cpt = cwd / f"{deffnm}.cpt"
    for attempt in range(1, 8):
        prev_mtime = cpt.stat().st_mtime if cpt.exists() else 0.0
        cmd = ["mdrun", "-deffnm", deffnm, "-ntmpi", "1", "-ntomp", "8", "-nb", "gpu", "-pme", "gpu", "-bonded", "gpu", "-cpt", "5"]
        if resume and cpt.exists(): cmd.extend(["-cpi", f"{deffnm}.cpt", "-append"])
        r = run_gmx(cmd, cwd, check=False)
        if r.returncode == 0:
            return
        new_mtime = cpt.stat().st_mtime if cpt.exists() else 0.0
        if resume and new_mtime > prev_mtime + 10.0:
            log_msg(f"  [AUTO-RESUME {attempt}/7] Transient GPU interrupt on {deffnm}; checkpoint advanced, retrying in 15s...")
            time.sleep(15)
            continue
        raise RuntimeError(f"GMX failed without checkpoint progress ({deffnm}):\n{r.stderr[-1200:]}")
    raise RuntimeError(f"GMX exceeded 7 auto-resume attempts on {deffnm}")

def make_index(gro_path: Path, ndx_path: Path):
    lines = gro_path.read_text(encoding="utf-8").splitlines()
    n = int(lines[1].strip())
    all_idx, sol_idx, mp_idx = list(range(1, n + 1)), [], []
    for i, ln in enumerate(lines[2:2 + n], 1):
        resn = ln[5:10].strip()
        if resn in ("HOH", "NA", "CL"): sol_idx.append(i)
        else: mp_idx.append(i)
    def fmt(name, arr):
        out = [f"[ {name} ]"]
        for k in range(0, len(arr), 15): out.append(" ".join(f"{x:6d}" for x in arr[k:k+15]))
        return "\n".join(out)
    ndx_path.write_text(fmt("System", all_idx) + "\n" + fmt("Memb_Prot", mp_idx) + "\n" + fmt("Solvent", sol_idx) + "\n")

def write_mdps(cwd: Path, seed: int):
    (cwd / "em.mdp").write_text("integrator = steep\nemtol = 500.0\nemstep = 0.01\nnsteps = 10000\ncutoff-scheme = Verlet\ncoulombtype = PME\nrcoulomb = 1.0\nrvdw = 1.0\npbc = xyz\n")
    common = ("constraint_algorithm = lincs\nconstraints = h-bonds\nlincs_iter = 1\nlincs_order = 4\n"
              "cutoff-scheme = Verlet\ncoulombtype = PME\nrcoulomb = 1.0\nrvdw = 1.0\nDispCorr = EnerPres\n"
              "tcoupl = V-rescale\ntc-grps = Memb_Prot Solvent\ntau_t = 0.5 0.5\nref_t = 310 310\n"
              "comm-mode = Linear\ncomm-grps = Memb_Prot Solvent\npbc = xyz\n")
    (cwd / f"nvt_{seed}.mdp").write_text(f"integrator = md\ndt = 0.002\nnsteps = 50000\nnstenergy = 5000\nnstlog = 5000\ncontinuation = no\ngen_vel = yes\ngen_temp = 310\ngen_seed = {seed}\n" + common)
    pc = "pcoupl = C-rescale\npcoupltype = semiisotropic\ntau_p = 5.0\nref_p = 1.0 1.0\ncompressibility = 4.5e-5 4.5e-5\n"
    (cwd / f"npt_{seed}.mdp").write_text(f"integrator = md\ndt = 0.002\nnsteps = 250000\nnstenergy = 10000\nnstlog = 10000\ncontinuation = yes\ngen_vel = no\n" + common + pc)
    # Production: 100 ns (25,000,000 steps x 4 fs = 100,000 ps), XTC every 100 ps (25,000 steps -> 1001 frames)
    (cwd / f"md_{seed}.mdp").write_text(f"integrator = md\ndt = 0.004\nnsteps = 25000000\nnstxout-compressed = 25000\nnstenergy = 25000\nnstlog = 25000\ncontinuation = yes\ngen_vel = no\n" + common + pc)

PLAN = [
    ("apo_compact",  [(1, 42)]),
    ("ngi1_compact", [(1, 42), (2, 137), (3, 2026)]),
    ("olap_compact", [(1, 42), (2, 137), (3, 2026)]),
]

for sys_name, reps in PLAN:
    sdir = MDIR / sys_name
    make_index(sdir / "init.gro", sdir / "index.ndx")
    write_mdps(sdir, 42)
    if not (sdir / "em.gro").exists():
        log_msg(f"[{sys_name}] Running EM...")
        run_gmx(["grompp", "-f", "em.mdp", "-c", "init.gro", "-p", "topol.top", "-n", "index.ndx", "-o", "em.tpr", "-maxwarn", "2"], sdir)
        run_gmx(["mdrun", "-deffnm", "em", "-ntmpi", "1", "-ntomp", "8", "-nb", "gpu"], sdir)
    for rep, seed in reps:
        write_mdps(sdir, seed)
        tag = f"md_rep{rep}"
        if (sdir / f"{tag}.gro").exists():
            log_msg(f"[{sys_name}] {tag} already completed, skipping.")
            continue
        if not (sdir / f"npt_rep{rep}.gro").exists():
            log_msg(f"[{sys_name}] Rep {rep} (seed={seed}): 100 ps NVT + 500 ps semi-isotropic NPT...")
            run_gmx(["grompp", "-f", f"nvt_{seed}.mdp", "-c", "em.gro", "-p", "topol.top", "-n", "index.ndx", "-o", f"nvt_rep{rep}.tpr", "-maxwarn", "2"], sdir)
            run_gpu(f"nvt_rep{rep}", sdir)
            run_gmx(["grompp", "-f", f"npt_{seed}.mdp", "-c", f"nvt_rep{rep}.gro", "-t", f"nvt_rep{rep}.cpt", "-p", "topol.top", "-n", "index.ndx", "-o", f"npt_rep{rep}.tpr", "-maxwarn", "2"], sdir)
            run_gpu(f"npt_rep{rep}", sdir)
        if not (sdir / f"{tag}.tpr").exists():
            run_gmx(["grompp", "-f", f"md_{seed}.mdp", "-c", f"npt_rep{rep}.gro", "-t", f"npt_rep{rep}.cpt", "-p", "topol.top", "-n", "index.ndx", "-o", f"{tag}.tpr", "-maxwarn", "2"], sdir)
        log_msg(f"[{sys_name}] Starting/Resuming {tag} (100 ns explicit-POPC GPU MD, HMR 4 fs)...")
        run_gpu(tag, sdir, resume=True)
        perf = [ln for ln in (sdir / f"{tag}.log").read_text(errors="replace").splitlines() if "Performance:" in ln]
        log_msg(f"[{sys_name}] {tag} COMPLETED! {perf[-1] if perf else ''}")

log_msg("=== ALL 700 ns EXPLICIT-POPC STT3B GPU MD TRAJECTORIES COMPLETE! ===")
