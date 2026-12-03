Ferrite–LLFEM mixed csavarási próba

A két Julia-szkript ugyanazt a nagy alakváltozású feladatot oldja meg.
A geometria 10×1×1-es hasáb, 80 hexaéderrel. Az elmozdulás Q2, a nyomás
folytonos Q1. 3189 szabad ismeretlen, elemenként 27 és felületenként 9
Gauss-pont. A bal lap teljesen befogott, a jobb lapon F*t0 követőteher hat.
A mixed Neo-Hooke energiából automatikus deriválás adja a belső reziduumot
és a tangensét. A követőteher deriváltja is része a Newton-tangensnek.

Futtatás ebből a könyvtárból, az LLFEM működő Julia-környezetével:
    julia --project=. -e 'using Pkg; Pkg.instantiate()'
    bash run.sh
Opcionálisan adj meg kimeneti könyvtárat a run.sh első argumentumaként.
A repón kívüli példányhoz a LLFEM_BENCH_REPO változó adja meg a repó útját.
Az LLFEM futtatókód a repó és a szokásos Julia-környezet csomagjait használja.

A két futás sorrendben, egy Julia- és BLAS-szállal történik. Két melegítő
Newton-korrekció után nulláról kezdődik a teljes időmérés. Az összeállítás
mikromérése külön, azonos előírt deformált állapoton és λ=0,37-nél fut.
A mikromérés 9 előmelegített hívás mediánját és az egy hívásra jutó Julia-
allokációt rögzíti. A teljes Newton-idő magában foglalja a lineáris megoldást
és a reziduum ellenőrzését. Az LLFEM lineáris szakasza a solveField teljes
útját jelenti. A Ferrite közvetlenül a szabad ismeretlenek változóin oldja
meg a rendszert. A Ferrite a bal lap csomópontjait koordináta alapján rögzíti,
mert a Ferrite 1.6 Q2 felületi ConstraintHandler útja Julia 1.13.4 alatt
hibát adott ennél a példánál.

A Ferrite egy közös lokális Hessianból állítja össze a mixed blokkokat és
újrahasználja a globális ritka mátrixot. Az LLFEM a meglévő DSL-lel és
geometriai cache-sel fut. Az idők e két megvalósításra vonatkoznak.
A compare.jl ellenőrzi a teherlépéseket, iterációkat és a mezőket 45 pontban.

A rögzített mérés Julia 1.13.4, ForwardDiff 1.5.0 és Ferrite 1.6.0 mellett készült.
A CSV első összeállítási értékébe a két kódban a Julia-fordítás eltérő része
eshet bele. A sebességi összevetés alapja az előmelegített futás.
