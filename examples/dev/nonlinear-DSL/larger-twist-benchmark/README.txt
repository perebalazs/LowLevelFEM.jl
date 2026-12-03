Nagyobb csavarási próba – LLFEM, Ferrite, FEniCSx, Gridap

A run_all.sh egymás után futtatja a négy mérést, egy szálon. n=3,
order=2, 270 hexaéder, 9316 szabad ismeretlen, Q2/Q1, 27/9 Gauss-pont.
Az LLFEM repóban a nonlinear-DSL/larger-twist-benchmark könyvtárból:
    julia --project=env -e 'using Pkg; Pkg.instantiate()'
    timeout --signal=TERM --kill-after=20s 55m bash run_all.sh
    julia --startup-file=no --threads=1 compare.jl
    python3 report.py
A FEniCSx-et a rendszer /usr/bin/python3 parancsának kell elérnie.
A Gridap a Julia szokásos v1.13 környezetében szükséges.
A repón kívüli futtatáshoz a LLFEM_BENCH_REPO környezeti változóval
adható meg az LLFEM repó útvonala. A régebbi kimeneteket mentsd el az
újrafuttatás előtt, mert a futtató a saját run.log és memory.txt fájljait
felülírja. A mért adatok és részletes megjegyzések a comparison.txt-ben,
a timing-memory.csv-ben és az egyes programok run.log fájljaiban találhatók.

A geometria és a követőterhelés megegyezik a neo-hookean-twist-mixed-p
példával. Az előmelegítés két korrekcióból áll. Utána minden megoldás
nulláról fut a teljes λ=1 terhelésig, ugyanazzal az adaptív teherléptetéssel.
A compare.jl a végső elmozdulást és nyomást 45 belső pontban ellenőrzi.
A memória a teljes folyamat RSS-csúcsértéke, a JIT-fordítást is beleértve.
Ez az egyes futtatható programok memóriaigényét méri.

Ferrite 1.6 Q2 felületi ConstraintHandler útja Julia 1.13.4 alatt hibát adott
a korábbi próbánál. A Ferrite szkript a bal lap csomópontjait koordináta
alapján azonosítja és a szabad ismeretlenekre szűkített rendszert oldja meg.
A szabadenergia első és második deriváltja automatikusan készül. A többi
program is ugyanazt a szabadenergiát és teljes követőteher-tangenst használja.
