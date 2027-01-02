# Nemlineáris héj összehasonlítása

A kiinduló példa a szomszédos `llfem-shell-benchmark.jl`. A 200 × 80 × 2,5 mm-es lemezt bal oldalon befogjuk, jobb oldalon összesen −200 N függőleges erővel terheljük. A 4 × 2 Q9 elem 270 ismeretlenéből 240 szabad. A membrán, hajlítás és drilling integrálása 3 × 3, a nyírásé 2 × 2 pontos. A két Julia-példa közös kinematikát, anyagtörvényt, Newton-ciklust és ritka direkt megoldást használ.

## Futtatás ebből a könyvtárból

```bash
julia --project=. -e 'using Pkg; Pkg.instantiate()'
julia --project=. -t1 -O1 ferrite.jl
julia --project=. -t1 -O1 ferrite.jl --wide
julia --project=. -t1 -O1 gridap.jl --weak-only
julia --project=. -t1 -O1 gridap.jl --potential-only
```

A Gridap kapcsolók nélkül mindkét változatot futtatja. A potenciálos első futás különösen költséges lehet. A mérés egyetlen Julia- és BLAS-szálra készült.

## Értelmezés

A kiírás sorrendje a gyenge alak, majd a potenciál. Módszerenként az első számpár a reziduum és a tangens összeállítása a végállapotban (11 ismétlés), a második a teljes teherút (5 ismétlés). Az első érték a medián idő ms-ban, a második az adott futás összes allokációja MiB-ban. A tartomány a legkisebb és legnagyobb idő. A háló, a terhelés és az előkészítés kívül esik a mérésen. A terhelési szintek 25%, 62,5% és 100%. A referencialehajlás a szabad él menti átlag, −22,94119895 mm.

A Ferrite változat előre eltárolja a geometriai B mátrixokat. Az AD a Gauss-pontban működik. A `--wide` kapcsoló azonos mechanika mellett zérus sorokat illeszt be a síkon kívüli deriváltak helyére, így a 15 és 9 bemenetből 21 és 12 lesz. Ez az AD bemeneti méretének és a B mátrix méretének együttes hatását vizsgálja.

A Gridap a gyenge alaknál az elem reziduumát deriválja. A potenciálnál a gradiens és a Hess-mátrix külön készül. A gyenge alakban az erőket és a nyomatékokat külön függvényként hívjuk meg, így a lokális számítás részben ismétlődik. A futásidők az adott megvalósításokat jellemzik.
