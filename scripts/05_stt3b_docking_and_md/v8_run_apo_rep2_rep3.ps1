$ErrorActionPreference = "Continue"
$gmx = "D:\gromacs2025.1GPU\bin\gmx.EXE"
$dir = "d:\Users\31675\Desktop\铁死亡肺腺癌\LUAD_FerroAxis\data\md\stt3b_md\apo_compact"
$log = "d:\Users\31675\Desktop\铁死亡肺腺癌\LUAD_FerroAxis\results\v8_singlesample_audit\apo_rep2_rep3_runner.log"
New-Item -ItemType Directory -Force -Path (Split-Path $log) | Out-Null
Set-Location $dir

function Run-Rep([int]$rep, [int]$seed) {
    $ts = Get-Date -Format "yyyy-MM-dd HH:mm:ss"
    Add-Content $log "[$ts] Starting Apo rep$rep (seed=$seed)"
    # Create seed-specific NVT mdp from nvt_42.mdp
    $nvtMdp = "nvt_$seed.mdp"
    (Get-Content "nvt_42.mdp") -replace "gen_seed\s*=\s*42", "gen_seed = $seed" | Set-Content $nvtMdp

    # 1. NVT (100 ps)
    if (-not (Test-Path "nvt_rep$rep.gro")) {
        & $gmx grompp -f $nvtMdp -c em.gro -r em.gro -p topol.top -n index.ndx -o "nvt_rep$rep.tpr" -maxwarn 2 *>> $log
        if ($LASTEXITCODE -ne 0) { throw "grompp nvt_rep$rep failed" }
        & $gmx mdrun -deffnm "nvt_rep$rep" -ntmpi 1 -ntomp 8 -nb gpu -pme gpu -bonded gpu -update gpu *>> $log
        if ($LASTEXITCODE -ne 0) { throw "mdrun nvt_rep$rep failed" }
    }
    # 2. NPT (500 ps)
    if (-not (Test-Path "npt_rep$rep.gro")) {
        & $gmx grompp -f npt_42.mdp -c "nvt_rep$rep.gro" -t "nvt_rep$rep.cpt" -p topol.top -n index.ndx -o "npt_rep$rep.tpr" -maxwarn 2 *>> $log
        if ($LASTEXITCODE -ne 0) { throw "grompp npt_rep$rep failed" }
        & $gmx mdrun -deffnm "npt_rep$rep" -ntmpi 1 -ntomp 8 -nb gpu -pme gpu -bonded gpu -update gpu *>> $log
        if ($LASTEXITCODE -ne 0) { throw "mdrun npt_rep$rep failed" }
    }
    # 3. Production MD (100 ns, 4 fs HMR, checkpoint every 5 min, safe auto-resume)
    $attempt = 0
    while (-not (Test-Path "md_rep$rep.gro") -and $attempt -lt 6) {
        $attempt++
        if ((Get-ChildItem -Filter "step*.pdb").Count -gt 0) {
            throw "MD blowup detected (step*.pdb present) for md_rep$rep"
        }
        if (-not (Test-Path "md_rep$rep.tpr")) {
            & $gmx grompp -f md_42.mdp -c "npt_rep$rep.gro" -t "npt_rep$rep.cpt" -p topol.top -n index.ndx -o "md_rep$rep.tpr" -maxwarn 2 *>> $log
            if ($LASTEXITCODE -ne 0) { throw "grompp md_rep$rep failed" }
        }
        & $gmx mdrun -deffnm "md_rep$rep" -cpi "md_rep$rep.cpt" -ntmpi 1 -ntomp 8 -pin on -nb gpu -pme gpu -bonded gpu -update gpu -cpt 5 *>> $log
        if ($LASTEXITCODE -ne 0 -and -not (Test-Path "md_rep$rep.gro")) {
            $tsE = Get-Date -Format "yyyy-MM-dd HH:mm:ss"
            Add-Content $log "[$tsE] md_rep$rep transient exit=$LASTEXITCODE (attempt $attempt); sleeping 15s before resume"
            Start-Sleep -Seconds 15
        }
    }
    if (-not (Test-Path "md_rep$rep.gro")) { throw "mdrun md_rep$rep failed after $attempt attempts" }
    $ts2 = Get-Date -Format "yyyy-MM-dd HH:mm:ss"
    Add-Content $log "[$ts2] Finished Apo rep$rep (100 ns)!"
    Write-Output "Finished Apo rep$rep at $ts2"
}

Run-Rep 2 137
Run-Rep 3 2025
Write-Output "ALL APO REPLICATES (rep2 & rep3) COMPLETE!"
