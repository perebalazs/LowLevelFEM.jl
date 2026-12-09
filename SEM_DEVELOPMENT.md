# Lazy SEM fejlesztési napló

## 1. szakasz · Általános GLL-integrálás

- Kiindulás 2026-12-09-én. A `SEM` branch munkafája tiszta volt, a helyi `origin/SEM` követő ág és a `HEAD` egyaránt a `9bcb5033` commitra mutatott. A tesztkörnyezet Julia 1.13.4, a Project verziója 1.20.1.
- `src/spectral.jl` állítja elő a GLL-pontokat és tenzorszorzat-súlyaikat. Az első referenciakoordináta fut a leggyorsabban, egyezően a spektrális elemek meglévő lokális számozásával. A térfogathoz és a peremhez az adott integrálási elem rendje tartozik. Egy 0D perempont súlya és integrálási mértéke egy.
- A lineáris, bilineáris és nemlineáris gyenge alakok közös pontválasztót használnak. A közös elemkernelek a Gmsh-alakfüggvényeket, a geometriai leképezést, a mezőfüggő együtthatókat és súlyokat a választott pontokban értékelik ki. A mátrix és a vektor a Gmsh-reprezentációban készül, a meglévő `T` és `R` a megoldóhoz tartozik. A régi kísérleti GLL-tömegmátrix-összeállító és az ahhoz tárolt geometriai másolatok megszűntek.
- `gauss=:auto` spektrális mező jelenlétében GLL-t, a többi gyenge alaknál teljes Gauss-szabályt választ. Az összetett alak kibontott tagpárjai egyező szabályjelölésüket követik, eltérés esetén teljes Gauss-integrálást használnak. A nemlineáris tag egyetlen szabályt használ a teszt- és próbafüggvényekhez. Az explicit `:full`, `:reduced`, egész eltolás és Gmsh-szabálynév felülírja az automatikát. Az explicit `:gll` spektrális teszt- vagy próbamezőt igényel. A tisztán térbeli `integrate(P, group, f)` API a saját `order` paraméterét használja.
- A CSC szerkezeti minta független a kvadratúrától. A nemlineáris `AssemblyCache` a `:gll` azonosítót külön tárolja a Gmsh-szabálynevektől. Az IJV útvonal a meglévő Gmsh-geometriával, a CSC útvonal a meglévő lokális geometriai számítással működik. A ContactGap gyenge alak automatikus beállítása teljes Gauss-szabályt választ.

### Módosított fájlok

- `src/spectral.jl` – a GLL-szabály és a korábbi kísérleti összeállítás kiváltása.
- `src/multifield/bilinear_assembly.jl`, `linear_assembly.jl` – közös pontválasztás és 0D peremgeometria.
- `src/multifield/expressions.jl`, `compound_expressions.jl` – az alapértelmezés továbbítása a DSL útvonalain. A lineáris tagösszeg az egyes tagok összeállítóját hívja, így a tagsúly és az együtthatólánc is érvényesül.
- `src/nonlinearDSL.jl`, `src/multifield/assembly_cache.jl` – pontválasztás a `Nonlinear` és a `Potential` útvonalán, szabály szerint tárolt referenciageometria.
- `src/contact.jl` – a ContactGap alapértelmezett Gauss-integrálásának megtartása a DSL új alapértelmezése mellett.
- `test/test_spectral.jl`, `test/runtests.jl` – célzott spektrális tesztek bekötése.
- `docs/src/reference/solution.md` – rövid használati példa és szabályválasztás.

### Ellenőrzés

A spektrális tesztek harmad- és negyedfokú 1D/2D elemeket, globális `T/R` transzformációt, közvetlen kollokált tömegmátrixot, térfogati és peremalakokat, affin patch-tesztet, CSC/IJV egyezést és explicit Gauss-felülírást vizsgálnak. A görbült hálón a `Nonlinear`, `Potential`, véges differencia és geometriai cache egyezését is ellenőrzik.

- Célzott futás Julia 1.13.4-en, két Julia-szállal. `Lazy SEM weak-form quadrature`: 128/128 sikeres. `Lazy SEM nonlinear response and geometry cache`: 13/13 sikeres.
- Célzott Lagrange-regresszió Julia 1.13.4-en. `test_weakforms.jl`: 101/101, `test_coefficient_chains.jl`: 86/86, `test_nonlinearDSL.jl`: 47/47, `test_assembly_cache.jl`: 80/80. A ContactGap alapértelmezését a `test_contact.jl` további 90/90 ellenőrzése igazolta.
- A dokumentációban szereplő 1D példát közvetlenül a Markdown kódblokkjából futtattam. A számított mező `1e-12` abszolút tolerancián belül egyezett az `u(x)=x` megoldással.
- Teljes `test/runtests.jl` regresszió Julia 1.13.4-en, két Julia-szállal. 15 538/15 538 sikeres, a tesztösszesítő ideje 30 perc 29 másodperc. Ebben a 141 új spektrális ellenőrzés is benne van.
- `git diff --check`: sikeres. A teljes tesztbelépő a `test/runtests.jl`. A sandboxból a felhasználói Julia-depot csak olvasható, a validáció ideiglenes írható depotot és `--compiled-modules=existing` beállítást használt.

### Fennmaradó kérdések és következő lépés

- Következő szakasz a teljes hexaéderelemek `T/R` transzformációja. A GLL-szabály tenzorszorzata már előállítható három dimenzióban. A nyitott feladat a lokális GLL-rács és a globális élek, lapok orientációhelyes összerendelése, a görbült hexaéderek fizikai leképezése és a 3D validáció. A közös él helyi indexét a két végpont tagje alapján lehet irányítani, a lapét a négy sarok közös ciklikus sorrendjéből, a lap nyolc forgatását és tükrözését kezelve.
- A GLL-ponti állapot tárolásához a három meglévő mezőtípus `A` blokkjai használhatók. A `type` jelenleg a komponensszerkezetet is meghatározza. Egy külön mintavételi jelölés kisebb kockázattal vezethető be, mert megmaradnak a `:scalar`, `:v2D`, `:v3D` és tenzortípusok meglévő jelentései. A `Problem.basis` a közelítési teret írja le, ezért az egyes mezők tárolási pontjait külön kell azonosítani.
- A 3. szakaszban auditálandó az összes mezőeredményt létrehozó konstruktor az `operators.jl`-ben és a mező-, gradiens-, paraméterintegrálási, be- és kimeneti útvonalakon. A `nodesToElements` jelenleg változatlanul továbbadja az elementwise bemenetet, az `elementsToNodes` és `elementsToElements` Gmsh-lokális sorrendet feltételez. Az összeállítás előkészített együtthatói ma elemazonosítóból helyi Gmsh-értékekhez vezetnek és alakfüggvénnyel interpolálnak. GLL-állapothoz a mintavételi metaadatot az együttható-előkészítésen át is meg kell őrizni. A nemlineáris műveletek azonos GLL-pontokon dolgozzanak. Azonos GLL-szabálynál az összeállító közvetlenül olvassa a megfelelő pont értékét. Eltérő szabálynál külön döntés kell a tárolt anyagállapot átviteléről, mert egy interpolált értékhez nem tartozik ténylegesen végrehajtott anyagmodell-integráció. A meglévő `copy(::AbstractField)` lemásolja a helyi értékblokkokat, így a mintavételi metaadat továbbvitelével a konvergens és a próbaállapot külön példányban tartható.
- A spektrális tömegmátrix a transzformáció után kerekítési pontossággal diagonális. A tranziens megoldók szerkezeti `isdiag` vizsgálatát és a diagonális gyors útvonal feltételeit az 5. szakaszban külön kell ellenőrizni.

## 2. szakasz · Teljes hexaéderek

- A `SEM` ág az `a1d11e77` commitról, tiszta munkafáról indult.
- `src/spectral.jl` a Gmsh referenciakoordinátáiból rendezi tenzorszorzat-rácsba a teljes hexaéder lokális csomópontjait. A lokális `Tₑ` és `Rₑ` az egydimenziós barycentrikus Lagrange-interpoláció tenzorszorzata, a megfelelő sorok és oszlopok Gmsh-sorrendbe rendezésével. Így a Gmsh-bázis GLL-pontbeli értékei a határlapok egzakt zérus mintázatát is megtartják, ami a negyedfokú transzformációnál csökkentette a kerekítési hibát. A globális CSC-összeállítás és a komponensek kiterjesztése a meglévő közös útvonalakon történik.
- A GLL-pont globális azonosításához az azonos rácsindexű Gmsh-csomópont tagje szolgál. Az élek és lapok tengelycseréi és tükrözései mindkét rácson ugyanúgy hatnak az indexekre. A közös pontok isoparametrikus fizikai leképezéseit egyezésre ellenőrizzük. A külön csomóponttagű, azonos helyen fekvő pontok külön GLL-pontok maradnak.
- `test/test_spectral.jl` forgatott és görbült elempárral, tisztán élben vagy csúcsban találkozó elemekkel, valamint egybeeső, különálló elemekkel ellenőrzi a számozást. A független referencia a pontos geometriai leképezésből és annak Jacobi-determinánsából számolt GLL-tömegmátrix. A teszt lefedi az első–negyedfokú elemeket, a háromkomponensű mezőt és a 3D diffúziós patch-tesztet is.
- `docs/src/reference/solution.md` bemutatja, hogyan fut a meglévő diffúziós példa hexaéderhálón.

### Ellenőrzés

- Célzott `test/test_spectral.jl` futás Julia 1.13.4-en, két Julia-szállal. 425/425 új 3D ellenőrzés és 141/141 korábbi SEM-ellenőrzés sikeres. A 3D tesztekben a `R*T ≈ I` és a görbült háló független GLL-tömegreferenciájának abszolút toleranciája `1e-12`.
- Teljes `test/runtests.jl` regresszió Julia 1.13.4-en, két Julia-szállal és `-O0` beállítással. 15 963/15 963 sikeres, a tesztösszesítő ideje 8 perc 51 másodperc.
- `git diff --check`: sikeres.

### Fennmaradó kérdések és következő lépés

- A hexaéderek teljesek, konformak és egyenletes polinomrendűek. A globális tárolás a többi LLFEM-útvonalhoz hasonlóan folytonos, `1:P.non` Gmsh-számozást használ.
- A 3. szakaszban az elementwise mezők mintavételi metaadata és a `nodesToElements`, mezőalgebra, térbeli deriválás, együttható-kiértékelés és kiírás útvonala következik. A tenzorszorzatú GLL-pontok és helyi rácssorrend mindhárom dimenzióban előállnak. Az előzményfüggő és az aktuális próbaállapot szétválasztását külön tesztelje egy terhelés–tehermentesítés–újraterhelés példa.
