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

## 3. szakasz · GLL-ponti elementwise mezők

- A `SEM` ág a `49410e76` commitról, tiszta munkafáról indult.
- `ScalarField`, `VectorField` és `TensorField` külön `sampling` mezőt kapott. A `:lagrange` a Gmsh-lokális sorrend, a `:gll` a tenzorszorzatú GLL-rács. A globális `a` tárolás Gmsh-sorrendű. Spektrális `Problem`-en a helyfüggő elementwise konstruktor közvetlenül a GLL-pontokban hívja meg a felhasználói függvényt. Nodal bemenetből a `nodesToElements` és a térbeli deriválás alapértelmezésben GLL-értékeket ad. Meglévő elementwise adatok mintavétele alapértelmezésben megmarad.
- Az algebra a meglévő műveleteket használja. Az eredmény átveszi a mintavételt. Az eltérő mintavételű elementwise operandusokhoz explicit átmintavételezés kell. A GLL-deriválás a helyi GLL-bázist használja a Gmsh isoparametrikus geometriai Jacobi-mátrixával. Azonos fokú konform peremre a mező közvetlenül vihető át a helyi sorrend átrendezésével.
- A gyenge alak összeállítója az azonos GLL-szabály pontindexével közvetlenül olvassa a tárolt anyagállapotot, súlyt, együtthatót vagy algoritmikus tangenst. A GLL-pontokra tárolt előzményváltozót eltérő kvadratúra mellett explicit átmintavételezni kell. A Gmsh-nézetek a megjelenítéskor konvertálnak, a `probe` közvetlenül a GLL-interpolánst használja. A `loadField` régi mezőfájloknál `:lagrange` mintavételt ad.
- A teljes egytengelyű képlékenységi ciklusban a konvergens állapot a próbaértékelés bemenete. A próbaállapot új mezőkben keletkezik. A `copy` az elementwise értékblokkokat is másolja. A próbaállapot elfogadását a hívó végzi.

### Módosított fájlok

- `src/spectral.jl` – a GLL-mintavétel, az interpoláció, a lokális deriváltak és a pontbeli kiértékelés.
- `src/general/fields.jl`, `field_calculus.jl`, `field_builders.jl`, `field_mapping.jl`, `src/operators.jl`, `src/nabla.jl` – a mintavétel végigvitele konstruktorokon, mezőalgebrán, másoláson, deriváláson és mezőtranszfereken.
- `src/multifield/coefficients.jl`, `bilinear_assembly.jl`, `linear_assembly.jl`, `expressions.jl` és `src/nonlinearDSL.jl` – a tárolt GLL-értékek közvetlen kvadratúraponti használata.
- `src/general/integration.jl`, `io.jl`, `postprocessing.jl`, `src/parameterintegration.jl` – integrálás, mezőfájlok és Gmsh-nézetek. `src/nonlinear.jl` – az `energyMaterial` válaszainak mintavétele. A `src/linear.jl`, `poisson.jl`, `extra.jl` és a régi nemlineáris kernelek Gmsh-sorrendű bemenetet kérnek.
- `test/test_gll_fields.jl`, `test/test_spectral.jl`, `test/runtests.jl` – új GLL-mezőtesztek és explicit Gmsh-mintavétel abban a korábbi tesztben, amely a Gauss-felülírást ellenőrzi. `docs/src/reference/solution.md` – minimális képlékenységi példa.

### Ellenőrzés

- `test/test_gll_fields.jl` Julia 1.13.4-en, két Julia-szállal. 107/107 sikeres. A képlékenységi ciklus ellenőrzi a konvergens állapot megőrzését, a visszaterhelést és az algoritmikus tangens véges differenciás egyezését. Külön teszt ellenőrzi az `energyMaterial` GLL feszültségét és a gyenge alakban használt tangensét.
- Önállóan lefutott a dokumentáció képlékenységi példája. Három ellenőrzés sikeres.
- A `49410e76` verzióból ténylegesen mentett skalár-, vektor- és tenzormező betöltése 9/9 ellenőrzésen ment át. A régi mezők `sampling=:lagrange` értéket kaptak.
- Teljes `test/runtests.jl` regresszió Julia 1.13.4-en, két Julia-szállal és `-O0` beállítással. 16 070/16 070 sikeres, a tesztösszesítő ideje 9 perc 14 másodperc.
- `git diff --check`: sikeres.

### Fennmaradó kérdések és következő lépés

- A GLL-mintavétel a teljes tenzorszorzat-elemekre és konform, egyező fokú peremtranszferre terjed ki. A mintavételi rendet a tárolt elemazonosítókhoz tartozó aktív háló adja meg.
- A következő szakasz a `basis=:spectral` és a `reducedOrder=true` összekapcsolása. A Q2/Q1 és Q3/Q2 feladatoknál a külön próbafüggvénybázis mellett a magasabb rendű integrálási szabályt és a kisebb rendű mezőnek ebben a szabályban történő kiértékelését kell együtt vizsgálni.

## 4. szakasz · Vegyes rendű SEM

- A `SEM` ág az `abe50fc0` commitról, tiszta munkafáról indult.
- A kisebb rendű mezőhöz a `Tₑ` a `p-1` fokú GLL-értékeket a `p` fokú Gmsh-csomópontokba interpolálja, az `Rₑ` a `p` fokú interpolánst a kisebb rendű GLL-pontokban értékeli ki. A meglévő CSC-összeállítás téglalap alakú globális transzformációkat épít. A `reductionMatrices` a Lagrange-redukciót adja, a spektrális transzformáció a `spectralTransformation` hívással érhető el.
- A kisebb rendű GLL-rács közös pontjait a hordozó csúcs, él vagy lap csúcsazonosítói és a helyi rácsindexből képzett egész súlyok azonosítják. Az él megfordítása és a lap tengelycseréje ugyanúgy rendezi át a csúcsokat és a súlyokat. A fizikai pontokat az eredeti isoparametrikus leképezés adja.
- A meglévő gyenge alak összeállító a `p+1` pontú GLL-szabályt használja referenciatengelyenként. Mindkét mező és a GLL-anyagállapot ugyanott értékelődik ki. A multifield megoldó a transzformációval a kisebb rendű térre vetíti a reziduumot és a tangenst. A kisebb rendű tér GLL-bázisa ennél a szabálynál általában nem kollokált, ezért a hozzá tartozó tömegmátrixnak lehetnek diagonálison kívüli elemei.

### Módosított fájlok

- `src/spectral.jl` – a kisebb rendű lokális interpoláció, a globális számozás és a gyorsítótárazott spektrális metaadat.
- `src/general/materials_and_problems.jl`, `src/multifield/reduction.jl` – a spektrális fokszámcsökkentés bekötése a mezőkonstruktorba és a meglévő multifield transzformációba.
- `test/test_spectral_mixed_order.jl`, `test/runtests.jl` – 1D patch-teszt, forgatott és görbült hexaéderek, polinomreprodukció, vegyes tömeg- és peremmátrixok, a GLL-együtthatók közvetlen használata és vegyes hiperelasztikus feladatok.
- `docs/src/reference/solution.md` – minimális Q3/Q2 meződefiníció és a közös integrálási rend leírása.

### Ellenőrzés

- Célzott futás Julia 1.13.4-en, két Julia-szállal és `-O0` beállítással. 56/56 sikeres, ebből 12 transzformációs, 26 vegyes rendű kvadratúra- és 18 hiperelasztikus ellenőrzés.
- A vegyes hiperelasztikus próbák 2D-ben Q2/Q1 és Q3/Q2, 3D-ben Q2/Q1 mezőpárt használnak. A `Potential` tangense egyezik a reziduum centrális differenciájával. A meglévő `solveField` a pontos affin elmozduláshoz és konstans nyomáshoz konvergál. A kényszerezett, redukált rendszer reziduumának normája `1e-11` alatt marad.
- A teljes `test/runtests.jl` regresszió ugyanebben a Julia-környezetben 16 126/16 126 ellenőrzésen ment át. A tesztösszesítő ideje 6 perc 34 másodperc.
- `git diff --check`: sikeres.

### Fennmaradó kérdések és következő lépés

- A spektrális fokszámcsökkentés legalább másodfokú, egyenletes rendű, konform és teljes tenzorszorzat-hálóra vonatkozik. A konformitás a közös éleken és lapokon megfelelő közös Gmsh-csomópontokat és konzisztens geometriai leképezést feltételez.
- Az 5. szakaszban a spektrális transzformációt a meglévő koordinátarendszer- és kényszertranszformációkkal kell összehangolni. Külön ellenőrzendő az MPC és a periodikus peremfeltétel admisszibilis altere, a remote terhek leképezése, valamint a sajátérték- és a tranziens megoldók tömeg-, csillapítás- és merevségtranszformációja.

## 5. szakasz · Kényszerek és megoldók

- A `SEM` ág a `c14038ae` commitról, tiszta munkafáról indult.
- Az MPC egyenlete a Gmsh-térben értelmezett `(T[slave,:] - T[master,:])*q = 0`. Ha `D` a Gmsh-reprezentánsokra vetít, minden megengedett `q`-ra `D*T*q = T*q`, ezért `R*D*T*q = q`. Ha `R*D*T` a GLL-térben egyszerű azonosítás, a megoldó a megfelelő GLL-koordinátákat azonosítja. Az elkészült bázis oszlopain ellenőrzi a Gmsh-egyenleteket, így a bázis pontosan a megengedett alteret feszíti ki. Általános esetben a meglévő MPC-elimináció oldja meg az egyenleteket. A megszorítás és a Dirichlet-adatok átvitele ugyanazokat a Gmsh-reprezentánsokat használja.
- A teljes Dirichlet-nyomvonal értékét a mező rendjén interpoláljuk. Ha egy előírt csomóponti értékhez szabad GLL-koordináták is hozzájárulnak, a bázisban egy szabad koordinátát a csomóponti értékre cserélünk. Ez invertálható báziscsere, ezért a szabad tér és az előírt értékek átvihetők a statikus, modális és tranziens megoldókba.
- A meglévő `u_global = Q*T*q` sorrendben a koordinátarendszer a csomópontokban forgat. A lokális komponenseket interpoláljuk és kényszerezzük. A Galerkin-vetítés a merevséget, a tömeget, a csillapítást és a terhet ugyanebbe a térbe viszi.
- A külön távoli referenciapontok egységoszlopot kapnak. A multifield rendszerekben a megmaradó referenciaponti koordinátákat a prolongációból határozzuk meg. A restrikció ugyanis a referenciapontból olyan segédkoordinátát is kiértékelhet, amelynek nincs fizikai hatása. A meglévő merev forgatási leképezés a térfogati tömegből és merevségből állítja elő a forgási tehetetlenséget és a kapcsolt tagokat.
- A tranziens megoldó a spektrális tömeget diagonálisan tárolja, ha a diagonálison kívüli elemek a két érintett csomóponti tömeghez mérve kerekítési nagyságrendűek. Így a meglévő diagonális megoldás használható kollokált esetben.

### Módosított fájlok

- `src/spectral.jl`, `src/multifield/reduction.jl`, `src/multifield/boundary_and_material.jl` – a GLL-térben azonosítható MPC-k, a csomóponti Dirichlet-koordináták, a távoli referenciapontok és az inaktív segédkoordináták kezelése.
- `src/solve.jl`, `src/eigen.jl`, `src/transient.jl` – a közös kényszertranszformáció bekötése és a kollokált tömeg felismerése.
- `test/test_spectral_constraints.jl`, `test/test_coordinate_reduction.jl`, `test/test_transient_remote.jl`, `test/runtests.jl` – periodikus, pontszerű és lokális kényszerek, távoli erő és nyomaték, valamint modális és tranziens regressziók.
- `docs/src/reference/solution.md` – periodikus példa és a transzformációk használata.

### Ellenőrzés

- Célzott futás Julia 1.13.4-en, két Julia-szállal és `-O0` beállítással. 1009/1009 sikeres. A periodikus tesztek 2D teljes és csökkentett rendű éleket, valamint egy 3D-ben elforgatva párosított lapot vizsgálnak. A Gmsh-térben önállóan képzett nulltérből számolt sajátértékek egyeznek a spektrális eredményekkel.
- Az egyedi Gmsh-csomóponti megtámasztás statikus, modális és időfüggő adatokkal is működik. A távoli csatolási próbák közvetlen erőt és nyomatékot, az eredő merev forgást, az előírt forgási időfüggvényt és a független redukált CDM-, HHT- és FDM-referenciákat is ellenőrzik.
- A dokumentációból változtatás nélkül futtatott periodikus diffúziós példa `1e-12` abszolút toleranciával visszaadta a pontos megoldást.
- A teljes `test/runtests.jl` regresszió ugyanebben a Julia-környezetben 16 699/16 699 ellenőrzésen ment át. A tesztösszesítő ideje 8 perc 11 másodperc.
- `git diff --check` sikeres.

### Fennmaradó kérdések és következő lépés

- A periodikus MPC a Gmsh-ban definiált, magasabb rendű csomópontpárosítást használja. Az általános egyenlőségi kényszerek a szokásos eliminációt használják. Sűrűbbé váló kényszertranszformáció esetén a tömeg is csatolt maradhat.
- A 6. szakasz következik. A teljes Lazy SEM validációt és a minimalista felhasználói példákat kell lezárni, különösen a hullámterjedési és tranziens pontosságot, illetve a GLL-ponti anyagállapot gyakorlati használatát.

## 6. szakasz · Végső validáció és felhasználói példák

- A `SEM` ág az `e2211bb7` commitról, tiszta munkafáról indult. Ebben a szakaszban a tesztek és a dokumentáció bővült.
- A harmad- és negyedfokú görbült hexaéderek lokális `T/R` mátrixait a Lagrange-kardinálpolinomok közvetlen kiértékelésével ellenőrizzük. A független, közvetlen SEM-teszt a GLL-deriválási mátrixból, a geometria egzakt Jacobi-mátrixából és a GLL-súlyokból számolja a merevséget és a tömeget. A görbült négyszöghálón a spektrális és Lagrange statikus megoldás, valamint a sajátértékek azonos Gauss-kvadratúrával egyeznek.
- Külön mérjük a térbeli és időbeli hibát. A rögzített végű rúd első három tengelyirányú frekvenciáját az analitikus megoldással vetjük össze. Fix hálón egy diszkrét sajátmóduson a CDM és HHT elmozdulás- és sebességhibáját, valamint az FDM exponenciális lecsengését mérjük. A periodikus rúdon a haladó hullámot az analitikus megoldással hasonlítjuk össze rácspontok közötti helyeken is.
- A dokumentáció öt ellenőrizhető SEM-példát tartalmaz. A képlékeny rúd példájában a három terhelési lépés mindegyike egyensúlyra konvergál, és a GLL-ponti próbaállapotot csak konvergencia után fogadja el.

### Módosított fájlok

- `test/test_spectral.jl`, `test/test_spectral_waves.jl`, `test/runtests.jl`, `test/README.md` – a független transzformációs, közvetlen SEM-, bázisinvariancia- és hullámpróbák, valamint a futtatásuk.
- `docs/src/reference/solution.md`, `docs/src/reference/transient.md`, `docs/src/manual/assembly-and-solvers.md`, `docs/README.md` – a spektrális útmutató, a bekötött példák és az ellenőrzésük.

### Ellenőrzés

- A célzott `test/test_spectral.jl` és `test/test_spectral_waves.jl` futás Julia 1.13.4-en, két szállal és `-O0` beállítással 595/595 ellenőrzésen ment át.
- Az első három axiális sajátfrekvencia legnagyobb relatív hibája 4-ről 8 elemre finomítva harmadfokon `2.93e-4 → 4.43e-6`, negyedfokon `4.52e-6 → 1.81e-8`. A fix hálós CDM-, HHT- és FDM-próbában az időlépés felezése közel négyszeres hibacsökkenést adott.
- A haladó hullám negyedperiódusnyi futása után a mért legnagyobb abszolút eltérés öt rácspontok közötti helyen az elmozdulásban `1.07e-5`, a sebességben `4.21e-4`. A diszkrét mechanikai energia relatív eltérése `1.97e-5`.
- A teljes `test/runtests.jl` regresszió ugyanebben a Julia-környezetben 16 728/16 728 ellenőrzésen ment át. A tesztösszesítő ideje 10 perc 47 másodperc.
- Mind az öt SEM-példa futtatható. A plasztikus rúd első futásakor a folyásfelületen jelentkező kerekítési eltérés pontonként különböző tangenst választott. A javított példában a feszültségtolerancia egységesen a rugalmas ágat választja a folyásfelület közvetlen közelében. A javított példát külön újrafuttattuk. A három végelmozdulás `0.23, 0.21, 0.35`, az anyagállapot egyezik az analitikus megoldással.
- A szigorú helyi dokumentációs build mindkét ellenőrzése és a `git diff --check` sikeres.

### Hatókör

- A hullám- és diszperziómérés homogén, egydimenziós referenciafeladatra vonatkozik. A 2D és 3D lefedettséget az affin patch-tesztek, a görbült geometria, a közvetlen SEM-összehasonlítás, a vegyes rendű hiperelasztikus feladatok és a kényszerezett tranziens próbák adják.
- A GLL-mintaelrendezés, az explicit kvadratúra és a kényszerkezelés határait a korábbi szakaszok és a felhasználói útmutató rögzítik.
