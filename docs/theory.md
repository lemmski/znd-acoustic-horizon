# Detonaatiofysiikan matemaattinen ja fysikaalinen teoria

> **Kohde:** Kattavan suomenkielisen detonaatiofysiikan tieteellisen raportin teoriaosuus.  
> **Verifiointiskripti:** `verify_theory.py` (kaikki algebralliset identiteetit, raja-arvot, entropian derivaatat, ZND-differentiaaliyhtälöiden integrointi ja numeerinen vertailutaulukko tarkistettu koneellisesti).

---

## 0. Merkinnät, koordinaatisto ja keskeinen terminologia

### 0.1 Koordinaatisto ja perussuureet

Tarkastellaan yksiulotteista (1D), tasaista ja ajallisesti stationaarista palamis- tai detonaatioaaltoa, joka etenee laboratoriokoordinaatistossa positiiviseen $`x_\mathrm{lab}`$-suuntaan vakionopeudella $`D > 0`$ levossa olevaan reagoimattomaan väliaineeseen (alkutila $`1`$). Aaltoon sidottu, aaltorintamasta taaksepäin reaktiovyöhykkeeseen osoittava koordinaatti määritellään seuraavasti:

```math
\xi \equiv D t - x_\mathrm{lab}.
```

Tällöin etenevä aaltorintama (johtava iskuaalto) sijaitsee paikassa $`\xi = 0`$, reagoimaton väliaine alueessa $`\xi < 0`$ ja reaktiovyöhyke sekä palamistuotteet alueessa $`\xi > 0`$. Merkitään hiukkasnopeutta laboratoriokoordinaatistossa symbolilla $`w`$ ja virtausnopeutta aaltorintamaan sidotussa koordinaatistossa symbolilla $`u`$:

```math
u(\xi) = D - w(\xi) > 0.
```

Reagoimattomassa levossa olevassa kaasussa $`w_1 = 0`$, joten $`u_1 = D > 0`$. Stationaarisessa 1D-virtauksessa aineen aikaderivaatta (materiaaliderivaatta) saa yksinkertaisen muodon

```math
\frac{\mathrm{D}}{\mathrm{D}t} = u \frac{\mathrm{d}}{\mathrm{d}\xi}.
```

Merkkikonventio on yksiselitteinen:
- Jos $`w_2 = D - u_2 > 0`$, palamistuotteet virtaavat laboratoriokoordinaatistossa **samaan suuntaan** kuin aaltorintama (detonaatio).
- Jos $`w_2 = D - u_2 < 0`$, palamistuotteet laajenevat laboratoriokoordinaatistossa **vastakkaiseen suuntaan** aaltorintamaan nähden (deflagraatio).

Käytettävät alaindeksit ja tilasuureet:
- Alaindeksi $`1`$: reagoimaton alkutila ($`\xi < 0`$, $`\lambda = 0`$).
- Alaindeksi $`\mathrm{vN}`$: von Neumannin piikki välittömästi inertin johtavan iskuaallon takana ($`\xi = 0^+`$, $`\lambda = 0^+`$).
- Alaindeksi $`2`$: loppu- tai kemiallinen tasapainotila aallon takana ($`\lambda = 1`$).
- Alaindeksit $`\mathrm{CJ}`$ (tai $`J_+`$ ylemmälle detonaatio-CJ-pisteelle ja $`J_-`$ alemmalle deflagraatio-CJ-pisteelle): Chapman–Jouguet-tilat.
- Suureet: paine $`p`$, tiheys $`\rho`$, ominaistilavuus $`v = 1/\rho`$, lämpötila $`T`$, ominaisentropia $`s`$, paikallinen jäädytetty äänennopeus $`c_f`$ ja tasapainoäänennopeus $`c_e`$ (polytrooppisessa vakio-$`\gamma`$-kaasussa $`c = \sqrt{\gamma p v}`$), aaltokoordinaatiston Mach-luku $`M = u/c`$, aallon etenemisen Mach-luku $`M_1 = D/c_1`$.

### 0.2 Termodynaaminen energiakonventio ja dimensioton esitys

Merkitään symbolilla $`e(p, v, \boldsymbol{\lambda})`$ **kokonaisominaissisäenergiaa** (terminen eli tuntuva sisäenergia + kemiallinen muodostumisenergia) ja symbolilla $`h(p, v, \boldsymbol{\lambda}) = e + p v`$ **kokonaisominaisentalpiaa** (*total specific enthalpy*). Yksivaiheisen eksotermisen reaktion polytrooppiselle (kalorisesti ideaaliselle) kaasulle, jonka adiabaattivakio $`\gamma = c_p / c_v > 1`$ ja moolimassa $`W`$ oletetaan vakioiksi, tilanyhtälöt ovat:

```math
p v = R T, \qquad e(p, v, \lambda) = \frac{p v}{\gamma - 1} - \lambda q, \qquad h(p, v, \lambda) = \frac{\gamma}{\gamma - 1} p v - \lambda q,
```

missä $`\lambda \in [0, 1]`$ on reaktion edistymisaste ($`\lambda = 0`$ reagoimaton, $`\lambda = 1`$ täysin palanut), $`R = R_u / W`$ on kaasun ominaiskaasuvakio ja $`q > 0`$ on reaktion ominaislämpöarvo (vapautuva kemiallinen energia massayksikköä kohden). (Mikäli $`e_\mathrm{th} = p v / (\gamma - 1)`$ varataan pelkälle termiselle sisäenergialle, $`e_2 - e_1 = (e_{\mathrm{th},2} - e_{\mathrm{th},1}) - q`$; tässä raportissa käytetään yhtenäisesti kokonaisenergiaa $`e`$ ja kokonaisentalpiaa $`h`$.)

Dimensiottomat suhdeluvut ja lämpöarvon parametrit määritellään:

```math
\Pi \equiv \frac{p}{p_1}, \qquad \mathcal{V} \equiv \frac{v}{v_1} = \frac{\rho_1}{\rho}, \qquad \tilde{q} \equiv \frac{q}{p_1 v_1} = \frac{\gamma q}{c_1^2}, \qquad K \equiv \frac{(\gamma^2 - 1) q}{2 c_1^2} = \frac{\gamma^2 - 1}{2\gamma}\,\tilde{q}.
```

### 0.3 Keskeinen suomi–englanti-terminologia

| Suomenkielinen termi | Englanninkielinen vastine | Symboli / huomautus |
| :--- | :--- | :--- |
| Detonaatio | Detonation | Yliääninen reaktiivinen iskuaalto ($`M_1 > 1`$) |
| Deflagraatio / palamisaalto | Deflagration / combustion wave | Aliääninen palamisaalto ($`M_1 < 1`$) |
| Johtava iskuaalto / shokkiaalto | Leading shock wave | Inertti adiabaattinen epäjatkuvuus ($`\xi = 0`$) |
| von Neumannin piikki | von Neumann spike | Maksimipaine $`p_\mathrm{vN}`$ ja -tiheys $`\rho_\mathrm{vN}`$ |
| Induktiovyöhyke | Induction zone | Radikaalikertymän viivevyöhyke |
| Eksoterminen reaktiovyöhyke | Exothermic reaction zone | Pääasiallisen lämmönvapautumisen alue |
| Termisyys | Thermicity | $`\dot{\sigma}`$ (yksikkö $`\mathrm{s}^{-1}`$) |
| Ääniparametri | Sonic parameter | $`\eta = 1 - M_f^2`$ |
| Yleistetty CJ-ehto | Generalized CJ condition | $`\dot{\sigma} = 0`$ samanaikaisesti kun $`\eta = 0`$ |
| Patologinen / ominaisarvodetonaatio | Pathological / eigenvalue detonation | $`D_* > D_\mathrm{CJ}`$, loppupiste heikolla haaralla |
| Rayleighin suora | Rayleigh line | $`\frac{p - p_1}{v_1 - v} = \dot{m}^2`$ |
| Hugoniot'n / Crussardin käyrä | Hugoniot / Crussard curve | Tasapainon reaktiivinen epäjatkuvuuskäyrä |
| Taylorin harvennusaalto | Taylor rarefaction wave | Detonaatiota seuraava itseään toistava laajeneminen |
| Kolmoispiste / detonaatiosolu | Triple point / detonation cell | 3D-solurakenteen leikkauspiste, leveys $`\Lambda_\mathrm{cell}`$ |
| Deflagraatio–detonaatio-siirtymä | Deflagration-to-Detonation Transition (DDT) | Liekin kiihtyminen detonaatioksi |

---

## 1. ZND-detonaatiomalli (Zel'dovich–von Neumann–Döring)

Klassinen Chapman–Jouguet-teoria (1899–1905) käsittelee detonaatiota äärettömän ohuena epäjatkuvuutena, jolloin se ei kuvaa kemiallisen reaktion äärellistä nopeutta eikä aaltorintaman sisäistä rakennetta. 1940-luvulla toisistaan riippumatta kehitetty **ZND-malli** (Ja. B. Zeldovitš 1940, J. von Neumann 1942, W. Döring 1943) ratkaisee detonaation sisäisen spatiaalisen profiilin kytkemällä puristuvan virtauksen Eulerin yhtälöt äärellisnopeuksiseen kemialliseen kinetiikkaan.

### 1.1 Fysikaaliset oletukset

Standardi 1D-ZND-malli perustuu seuraaviin perusoletuksiin:
1. **Yksiulotteinen, tasomainen ja stationaarinen eteneminen:** Aalto etenee vakionopeudella $`D`$ tasorintamana ilman poikittaisia gradientteja ($`\partial/\partial y = \partial/\partial z = 0`$) ja aaltorintaman koordinaatistossa ajasta riippumattomana ($`\partial/\partial t = 0`$).
2. **Kitkaton ja diffuusioton Euler-virtaus:** Reaktiovyöhykkeessä molekyylitason kuljetusilmiöt — viskositeetti ($`\mu = 0`$), lämmönjohtuminen ($`\kappa = 0`$) ja ainediffuusio ($`\mathcal{D}_i = 0`$) — jätetään huomiotta. Dissipatiivinen kuljetus ja mekaaninen entropiantuotto keskittyvät yksinomaan äärettömän ohueen johtavaan iskuaaltoon kohdassa $`\xi = 0`$, jonka paksuus on muutaman molekyylien vapaan matkan luokkaa ($`\ell_\mathrm{shock} \sim \ell_\mathrm{mfp} \ll \ell_\mathrm{ind}, \ell_\mathrm{rxn}`$).
3. **Inertti adiabaattinen johtava iskuaalto:** Kemiallinen koostumus on jäädytetty iskuaallon yli ($`\lambda(\xi = 0^+) = 0`$), sillä molekyylien törmäysten translaatio- ja rotaatiorelaksaatio on kertaluokkia nopeampaa kuin kemiallisten sidosten katkeaminen.
4. **Äärellisnopeuksinen kemiallinen kinetiikka:** Kemiallisen tilan kehitystä kuvaa yksi reaktion edistymisaste $`\lambda \in [0, 1]`$ (tai yleisemmin $`N`$ reaktiokoordinaatin vektori $`\boldsymbol{\lambda} = (\lambda_1, \dots, \lambda_N)`$ tai massaosuudet $`\mathbf{Y} = (Y_1, \dots, Y_N)`$), jonka nopeuslaki on

   $`\displaystyle \frac{\mathrm{D}\lambda}{\mathrm{D}t} = u \frac{\mathrm{d}\lambda}{\mathrm{d}\xi} = r(p, v, \lambda),`$

   esimerkiksi yksivaiheisessa Arrheniuksen mallissa $`r = k (1 - \lambda)^\nu \exp\!\left(-E_a / (R_u T)\right)`$, missä $`E_a`$ on aktivointienergia ja $`\nu`$ reaktion kertaluku.
5. **Paikallinen terminen tasapaino ja häviöttömyys:** Kaasu noudattaa paikallista termodynaamista tilanyhtälöä $`e = e(p, v, \boldsymbol{\lambda})`$ ilman seinämähäviöitä (kitka, lämpöhäviö) tai ulkoisia tilavuusvoimia.

### 1.2 ZND-detonaation spatiaalinen rakenne

Kuljettaessa aaltokoordinaatistossa eteenpäin reagoimattomasta väliaineesta kohti palamistuotteita ($`\xi`$ kasvaa) detonaatio koostuu viidestä selvästi erottuvasta alueesta:

1. **Reagoimaton alkutila ($`\xi < 0`$):** Levossa oleva seos tilassa $`(p_1, \rho_1, T_1, \lambda = 0)`$. Aaltokoordinaatistossa virtaus saapuu iskuaaltoon yliäänisesti ($`u_1 = D > c_1`$, $`M_1 > 1`$), joten mitkään akustiset signaalit eivät voi edetä rintaman edelle varoittamaan tulevasta aallosta.
2. **Johtava inertti iskuaalto ($`\xi = 0`$) ja von Neumannin piikki ($`\xi = 0^+`$):** Virtaus puristuu epäjatkuvasti jäädytetyn iskuhugoniot'n ($`\lambda = 0`$, $`q = 0`$) ja Rayleighin suoran leikkauspisteeseen, **von Neumannin tilaan** ($`\mathrm{vN}`$). Tässä tilassa:
   - Paine $`p_\mathrm{vN}`$ ja tiheys $`\rho_\mathrm{vN}`$ saavuttavat **maksimiarvonsa** (ominaistilavuus $`v_\mathrm{vN}`$ miniminsä).
   - Aaltokoordinaatiston virtausnopeus putoaa äkillisesti yliäänisestä **aliääniseksi** ($`u_\mathrm{vN} < c_\mathrm{vN}`$, $`M_\mathrm{vN} < 1`$), ja laboratoriokoordinaatiston hiukkasnopeus $`w_\mathrm{vN} = D - u_\mathrm{vN}`$ saavuttaa maksiminsa.
   - Lämpötila hyppää adiabaattisen iskupuristuksen ansiosta korkeaan arvoon $`T_\mathrm{vN} \gg T_1`$, mikä käynnistää itsesyttymisen (autoignition) ilman lämmönjohtumista.
3. **Induktiovyöhyke ($`0 < \xi \lesssim \ell_\mathrm{ind}`$):** Korkealla aktivointienergialla ($`\theta \equiv E_a / (R_u T_\mathrm{vN}) \gg 1`$) reaktion alkuvaiheessa muodostuu ketjuhaaroittavia radikaaleja lähes termoneutraalisti ($`\lambda \ll 1`$, $`\dot{\sigma} \approx 0`$). Termodynaamiset suureet $`(p, \rho, T, u)`$ pysyvät lähes vakioina von Neumannin tasannearvoissa induktiopituuden $`\ell_\mathrm{ind} \sim u_\mathrm{vN} \tau_\mathrm{ind}`$ matkalla.
4. **Eksoterminen reaktiovyöhyke ($`\ell_\mathrm{ind} \lesssim \xi \le \ell_\mathrm{rxn}`$):** Kun kriittinen radikaalikonsentraatio ylittyy, tapahtuu terminen karkaaminen (*thermal runaway*) ja voimakas eksoterminen lämmönvapautuminen ($`\dot{\sigma} > 0`$). Virtaus laskeutuu pitkin samaa **Rayleighin suoraa** von Neumannin piikistä alaspäin kohti tasapainohugoniot'ta:
   - Paine $`p(\xi)`$ ja tiheys $`\rho(\xi)`$ laskevat monotonisesti; ominaistilavuus $`v(\xi)`$, aaltokoordinaatiston nopeus $`u(\xi)`$ ja Mach-luku $`M(\xi)`$ kasvavat monotonisesti kohti ääninopeutta ($`M \to 1`$).
   - **Hienovarainen lämpötilahuippu Rayleighin suoralla:** Vaikka $`p`$ ja $`\rho`$ saavuttavat maksiminsa von Neumannin piikissä, lämpötila $`T`$ jatkaa tyypillisissä kaasudetonaatioissa nousuaan lämmönvapautumisen myötä. Polytrooppisessa kaasussa ($`T/T_1 = \Pi \mathcal{V}`$) Rayleighin suoran $`\Pi(\mathcal{V}) = 1 + \gamma M_1^2 (1 - \mathcal{V})`$ varrella pätee eksaktisti:

     $`\displaystyle \frac{\mathrm{d}(T/T_1)}{\mathrm{d}\mathcal{V}}\Bigg|_\mathcal{R} = \Pi - \gamma M_1^2 \mathcal{V} = \Pi\!\left(1 - \gamma M^2\right).`$

     Reaktiovyöhykkeen sisäinen lämpötilamaksimi syntyy kohdassa $`M = 1/\sqrt{\gamma} < 1`$ aina kun $`M_\mathrm{vN} < 1/\sqrt{\gamma}`$, mikä pätee kun $`1 < \gamma < 3`$ ja $`M_1^2 > \frac{3\gamma - 1}{\gamma(3 - \gamma)}`$ (esim. $`M_1 > 1{,}195`$ kun $`\gamma = 1{,}4`$; vahvan iskun rajalla $`M_\mathrm{vN}^2 \to \frac{\gamma - 1}{2\gamma} < \frac{1}{\gamma}`$). Tällöin lämpötila saavuttaa **globaalin maksiminsa** reaktiovyöhykkeen sisällä vielä aliäänisessä kohdassa $`M = 1/\sqrt{\gamma} < 1`$ arvolla

     $`\displaystyle \frac{T_\mathrm{max}}{T_1} = \frac{(1 + \gamma M_\mathrm{CJ}^2)^2}{4 \gamma M_\mathrm{CJ}^2} \quad \Longrightarrow \quad \frac{T_\mathrm{max}}{T_\mathrm{CJ}} = \frac{(\gamma + 1)^2}{4\gamma} > 1`$

     (esim. $`\gamma = 1{,}4 \implies T_\mathrm{max}/T_\mathrm{CJ} = 1{,}0286`$ kohdassa $`M = 0{,}8452`$), jonka jälkeen lämpötila laskee hieman välillä $`1/\sqrt{\gamma} < M < 1`$ virtauksen kiihtyessä kohti äänitasoa, kun kineettisen energian kasvu ylittää jäljellä olevan lämmönvapautumisen.
5. **Tasapaino- ja äänitaso ($`\xi = \ell_\mathrm{rxn}`$, CJ-taso) sekä Taylorin harvennusaalto:** Itsekantavassa normaalissa CJ-detonaatiossa kemiallinen tasapaino ($`\lambda = 1`$, $`\dot{\sigma} = 0`$) saavutetaan samanaikaisesti ääninopeuden ($`M = 1`$, $`u = c`$) kanssa. Äänitason takana ($`\xi > \ell_\mathrm{rxn}`$) virtaus liittyy epästationaariseen, itseään toistavaan **Taylorin harvennusaaltoon** (*Taylor rarefaction wave*), joka hidastaa palamistuotteet laboratoriokoordinaatistossa levon tilaan (esim. suljetun putken päässä) ilman että takaosan painehäiriöt pystyvät läpäisemään äänitasoa.

### 1.3 Differentiaalirakenne: 1D-ZND-yhtälöt ja termisyys $`\dot{\sigma}`$

Lähtökohtana ovat stationaariset 1D-reaktiiviset Eulerin yhtälöt aaltokoordinaatistossa ($`\xi = D t - x_\mathrm{lab}`$, $`u > 0`$):

```math
\frac{\mathrm{d}(\rho u)}{\mathrm{d}\xi} = 0, \qquad \rho u \frac{\mathrm{d}u}{\mathrm{d}\xi} + \frac{\mathrm{d}p}{\mathrm{d}\xi} = 0, \qquad \frac{\mathrm{d}}{\mathrm{d}\xi}\!\left(h + \frac{1}{2} u^2\right) = 0, \qquad u \frac{\mathrm{d}\lambda_i}{\mathrm{d}\xi} = r_i(p, \rho, \boldsymbol{\lambda}).
```

Yhdistämällä liikemäärä- ja energiayhtälöt saadaan virtausviivaa pitkin adiabaattinen työrelaatio (sisäinen kemiallinen vapautuminen ilman ulkoista lämpövirtaa):

```math
\frac{\mathrm{d}h}{\mathrm{d}\xi} - \frac{1}{\rho}\frac{\mathrm{d}p}{\mathrm{d}\xi} = 0 \quad \Longleftrightarrow \quad \frac{\mathrm{d}e}{\mathrm{d}\xi} + p \frac{\mathrm{d}v}{\mathrm{d}\xi} = 0.
```

Johdetaan yleinen termisyysyhtälö mielivaltaiselle tilanyhtälölle $`e = e(p, v, \boldsymbol{\lambda})`$. Differentioimalla $`e`$:

```math
\left(\frac{\partial e}{\partial p}\right)_{v,\boldsymbol{\lambda}} \mathrm{d}p + \left[\left(\frac{\partial e}{\partial v}\right)_{p,\boldsymbol{\lambda}} + p\right] \mathrm{d}v + \sum_{i=1}^{N} \left(\frac{\partial e}{\partial \lambda_i}\right)_{p,v,\lambda_{j\ne i}} \mathrm{d}\lambda_i = 0.
```

Jäädytetyssä isentrooppisessa muutoksessa ($`\mathrm{d}s = 0`$, $`\mathrm{d}\boldsymbol{\lambda} = 0`$) pätee $`\mathrm{d}e + p\,\mathrm{d}v = 0`$, josta **jäädytetty äänennopeus** (*frozen sound speed*) $`c_f`$ täyttää identiteetin

```math
c_f^2 \equiv \left(\frac{\partial p}{\partial \rho}\right)_{s,\boldsymbol{\lambda}} = -v^2 \left(\frac{\partial p}{\partial v}\right)_{s,\boldsymbol{\lambda}} = v^2 \frac{(\partial e/\partial v)_{p,\boldsymbol{\lambda}} + p}{(\partial e/\partial p)_{v,\boldsymbol{\lambda}}}.
```

Sijoittamalla tämä ja $`\mathrm{d}v = -\mathrm{d}\rho / \rho^2`$ energiayhtälöön sekä jakamalla termillä $`\rho c_f^2 (\partial e / \partial p)_{v,\boldsymbol{\lambda}}`$ saadaan:

```math
\frac{1}{\rho c_f^2}\frac{\mathrm{D}p}{\mathrm{D}t} - \frac{1}{\rho}\frac{\mathrm{D}\rho}{\mathrm{D}t} = \dot{\sigma},
```

missä **termisyys** (*thermicity*, yksikkö $`\mathrm{s}^{-1}`$) on

```math
\dot{\sigma} \equiv \sum_{i=1}^{N} \sigma_i \frac{\mathrm{D}\lambda_i}{\mathrm{D}t} = \sum_{i=1}^{N} \sigma_i r_i.
```

Termisyyskertoimelle $`\sigma_i`$ pätee kolme eksaktisti yhtäpitävää termodynaamista esitystä (todistettu ketju- ja kolmoistulosäännöillä ja tarkistettu numeerisesti skriptissä `verify_theory.py`):

```math
\sigma_i = -\frac{1}{\rho c_f^2 \left(\frac{\partial e}{\partial p}\right)_{v,\boldsymbol{\lambda}}} \left(\frac{\partial e}{\partial \lambda_i}\right)_{p,v,\lambda_{j\ne i}} = \frac{1}{\rho c_f^2}\left(\frac{\partial p}{\partial \lambda_i}\right)_{e,\rho,\lambda_{j\ne i}} = \rho\left(\frac{\partial v}{\partial \lambda_i}\right)_{p,h,\lambda_{j\ne i}}.
```

Fysikaalisesti $`\sigma_i`$ mittaa siis reaktion $`i`$ aiheuttamaa suhteellista isobaaris-isoentalpista tilavuudenlaajenemista (tai vastaavasti dimensiotonta isokooris-isoenergistä paineennousua).

- **Monikomponenttinen termisesti ideaalinen kaasuseos** (massaosuudet $`Y_i`$, moolimassat $`W_i`$, keskimoolimassa $`\bar{W} = (\sum_i Y_i/W_i)^{-1}`$, ominaisentalpiat $`h_i(T)`$ ja jäädytetty ominaislämpökapasiteetti $`c_{p,f} = \sum_i Y_i c_{p,i}(T)`$):

  $`\displaystyle \dot{\sigma} = \sum_{i=1}^{N} \left(\frac{\bar{W}}{W_i} - \frac{h_i}{c_{p,f} T}\right)\frac{\mathrm{D}Y_i}{\mathrm{D}t}.`$

  Huomionarvoista on, että $`\dot{\sigma}`$ voi muuttua negatiiviseksi joko endotermisten reaktioiden ($`\sum h_i \dot{Y}_i > 0`$, esim. dissosiaatio) tai moolimäärän vähenemisen ($`\sum \dot{Y}_i / W_i < 0`$, esim. rekombinaatio tai kondensaatio) vuoksi.
- **Yksivaiheinen vakio-$`\gamma`$-polytrooppinen kaasu** ($`e = p v / (\gamma - 1) - \lambda q`$, vakiomoolimassa):

  $`\displaystyle \sigma = \frac{(\gamma - 1) q}{c_f^2}, \qquad \dot{\sigma} = \frac{(\gamma - 1) q}{c_f^2}\,\dot{\lambda} = \frac{(\gamma - 1) q}{c_f^2}\,r.`$

Sijoittamalla massan ja liikemäärän säilymisestä seuraavat relaatiot $`\frac{1}{\rho}\frac{\mathrm{d}\rho}{\mathrm{d}\xi} = -\frac{1}{u}\frac{\mathrm{d}u}{\mathrm{d}\xi}`$ ja $`\frac{\mathrm{d}p}{\mathrm{d}\xi} = -\rho u \frac{\mathrm{d}u}{\mathrm{d}\xi}`$ termisyysyhtälöön $`\frac{u}{\rho c_f^2}\frac{\mathrm{d}p}{\mathrm{d}\xi} - \frac{u}{\rho}\frac{\mathrm{d}\rho}{\mathrm{d}\xi} = \dot{\sigma}`$ saadaan **1D-ZND-perusdifferentiaaliyhtälöryhmä**:

```math
\eta \frac{\mathrm{d}u}{\mathrm{d}\xi} = \dot{\sigma}, \qquad \eta \equiv 1 - M_f^2 = 1 - \frac{u^2}{c_f^2},
```

josta kaikki virtauskentän gradientit saadaan eksplisiittisesti:

```math
\frac{\mathrm{d}u}{\mathrm{d}\xi} = \frac{\dot{\sigma}}{\eta}, \qquad \frac{\mathrm{d}p}{\mathrm{d}\xi} = -\rho u \frac{\dot{\sigma}}{\eta}, \qquad \frac{\mathrm{d}\rho}{\mathrm{d}\xi} = -\frac{\rho}{u}\frac{\dot{\sigma}}{\eta}, \qquad \frac{\mathrm{d}v}{\mathrm{d}\xi} = \frac{v}{u}\frac{\dot{\sigma}}{\eta}, \qquad \frac{\mathrm{d}\lambda_i}{\mathrm{d}\xi} = \frac{r_i}{u}.
```

> **Huomautus jäädytetystä vs. tasapainoäänennopeudesta:** ZND-differentiaaliyhtälöissä ääniparametri $`\eta = 1 - u^2/c_f^2`$ riippuu *jäädytetystä* äänennopeudesta $`c_f`$, koska äärettömän korkeataajuiset akustiset häiriöt etenevät jäädytetyllä koostumuksella. Sen sijaan klassinen tasapainohugoniot'n tangenttiehto (luku 3) liittyy *tasapainoäänennopeuteen* $`c_e \le c_f`$. Kun kemiallinen tasapaino riippuu paineesta ($`(\partial \boldsymbol{\lambda}_\mathrm{eq}/\partial p)_s \ne 0`$), ero $`c_e < c_f`$ aiheuttaa hienovaraisen dispersiivisen poikkeaman, jota Wood & Salsburg (1960) ja Fickett & Davis (1979) analysoivat yleistetyn CJ-teorian puitteissa.

### 1.4 Yleistetty Chapman–Jouguet-ehto ja patologiset (ominaisarvo-)detonaatiot

ZND-yhtälöiden nimittäjä $`\eta = 1 - M_f^2`$ on välittömästi iskuaallon takana positiivinen ($`M_{f,\mathrm{vN}} < 1 \implies \eta > 0`$). Kun eksoterminen reaktio kiihdyttää virtausta ($`\dot{\sigma} > 0 \implies \mathrm{d}u/\mathrm{d}\xi > 0`$), $`M_f`$ kasvaa kohti yhtä ja $`\eta \to 0^+`$. Jos $`\eta = 0`$ saavutettaisiin pisteessä, jossa $`\dot{\sigma} \ne 0`$, gradientit $`\mathrm{d}u/\mathrm{d}\xi, \mathrm{d}p/\mathrm{d}\xi, \mathrm{d}\rho/\mathrm{d}\xi`$ hajaantuisivat äärettömään (epäfysikaalinen tukkeutumissingulariteetti / virtauksen kääntyminen). Säännöllisen ratkaisun olemassaolo vaatii siten **yleistetyn Chapman–Jouguet-ehdon**:

```math
\dot{\sigma} = 0 \quad \text{samanaikaisesti kun} \quad \eta = 1 - M_f^2 = 0.
```

Tämä ehto erottaa kaksi perustavanlaatuista detonaatioluokkaa:
1. **Normaali (monotonisesti eksoterminen) detonaatio:** Kun $`\dot{\sigma} > 0`$ koko reaktiovyöhykkeen ajan aina täydelliseen tasapainoon saakka ($`\dot{\sigma} = 0`$ vasta kun $`\lambda = 1`$), äänitaso $`\eta = 0`$ voi syntyä ainoastaan reaktion lopussa. Tällöin yleistetty ehto palautuu klassiseen tasapaino-CJ-detonaatioon nopeudella $`D = D_\mathrm{CJ}`$.
2. **Patologinen (ominaisarvo-)detonaatio (*pathological / eigenvalue detonation*):** Oletetaan, että reaktiomekanismin lämmönvapautuminen on **ei-monotonista** — esimerkiksi nopea eksoterminen vaihe $`\mathrm{A} \to \mathrm{B}`$ ($`+q_1 > 0`$) yhdistettynä hitaampaan endotermiseen vaiheeseen $`\mathrm{B} \to \mathrm{C}`$ ($`-q_2 < 0`$, kuten dissosiaatio, endoterminen sivureaktio tai moolimäärää vähentävä kondensaatio). Tällöin nettolämmönvapautuminen $`Q(\xi)`$ saavuttaa sisäisen maksimin $`Q_\mathrm{max} > Q_\mathrm{eq}`$ reaktiovyöhykkeen sisäpisteessä $`\xi_* < \infty`$, jossa termisyys vaihtaa merkkiä ($`\dot{\sigma} > 0`$ kun $`\xi < \xi_*`$, $`\dot{\sigma}(\xi_*) = 0`$ ja $`\dot{\sigma} < 0`$ kun $`\xi > \xi_*`$).
   - Jos aalto etenisi tasapainon CJ-nopeudella $`D_\mathrm{CJ}`$ (joka vastaa arvoa $`Q_\mathrm{eq}`$), Rayleighin suora ei edes leikkaisi väliaikaista $`Q_\mathrm{max}`$-Hugoniot-käyrää — virtaus tukkeutuisi ($`\eta \to 0`$ kun $`\dot{\sigma} > 0`$) ennen maksimilämmönvapautumista.
   - Stationaarinen, säännöllinen ratkaisu löytyy vain yhdelle yksikäsitteiselle **ominaisarvonopeudelle** $`D_* > D_\mathrm{CJ}`$, jolla integraalikäyrä kulkee täsmälleen **satulapisteen** (*saddle point*) $`(\eta = 0, \dot{\sigma} = 0)`$ kautta kohdassa $`\xi_*`$. Tällöin Rayleighin suora sivuaa väliaikaista $`Q_\mathrm{max}`$-Hugoniot-käyrää.
   - Satulapisteen $`\xi_*`$ jälkeen $`\eta < 0`$ ($`M_f > 1`$, yliääninen) **ja** $`\dot{\sigma} < 0`$ (endoterminen jälkivaihe), joten suhde $`\mathrm{d}u/\mathrm{d}\xi = \dot{\sigma}/\eta > 0`$ pysyy positiivisena: virtaus jatkaa sileää kiihtymistään yliääniseksi ja päätyy kemiallisessa tasapainossa ($`Q \to Q_\mathrm{eq}`$) **heikon detonaation haaralle** ($`M_2 > 1`$, $`p_2 < p_\mathrm{CJ}`$)!

*Numeerisesti verifioitu esimerkki (`verify_theory.py`):* Tarkastellaan kaksivaiheista peräkkäisreaktiota $`\mathrm{A} \xrightarrow{k_1} \mathrm{B} \xrightarrow{k_2} \mathrm{C}`$ tilariippumattomilla nopeuslaeilla $`r_1 = \frac{\mathrm{D}\lambda_1}{\mathrm{D}t} = k_1 (1 - \lambda_1)`$ ja $`r_2 = \frac{\mathrm{D}\lambda_2}{\mathrm{D}t} = k_2 (\lambda_1 - \lambda_2)`$ sekä nettolämmönvapautumisella $`\tilde{Q}(\lambda_1, \lambda_2) = \tilde{q}_1 \lambda_1 - \tilde{q}_2 \lambda_2`$. Parametreilla $`\gamma = 1{,}4`$, $`\tilde{q}_1 = 25`$, $`\tilde{q}_2 = 5`$ ($`\tilde{Q}_\mathrm{eq} = \tilde{q}_1 - \tilde{q}_2 = 20`$) ja $`k_1 = 5`$, $`k_2 = 1`$ lämmönvapautuminen saavuttaa maksimin $`\tilde{Q}_\mathrm{max} = 22{,}3357 > 20{,}0`$ reaktioajassa $`\tau_* = \frac{1}{k_1 - k_2}\ln\!\left(1 + \frac{\tilde{q}_1(k_1 - k_2)}{\tilde{q}_2 k_2}\right) = 0{,}7611`$, mikä määrää ominaisarvonopeuden $`M_* = 5{,}7097 > M_\mathrm{CJ} = 5{,}4217`$. Satulapisteen yli kulkeva sileä ratkaisu päätyy tasapainohugoniot'n heikolle yliääniselle haaralle tilaan $`\Pi_2 = 13{,}4729`$, $`\mathcal{V}_2 = 0{,}7267`$, $`M_2 = 1{,}3261 > 1`$. Todellisissa kaasujärjestelmissä patologinen detonaatio on klassisesti havaittu mm. $`\mathrm{H}_2\text{--Cl}_2`$-seoksissa (Zeldovitš & Ratner; Fickett & Davis) sekä kondensoivissa/dissosioituvissa järjestelmissä.

*(Sama yleistetty CJ-rakenne laajenee suoraan myös kaareville tai häviöllisille detonaatioille: poikkipinta-alan divergenssi lisää termisyyteen geometrisen häviötermin $`\dot{\sigma}_\mathrm{eff} = \dot{\sigma} - u \frac{1}{A}\frac{\mathrm{d}A}{\mathrm{d}\xi}`$, jolloin äänitaso $`\eta = 0`$ siirtyy reaktiovyöhykkeen sisään, $`D < D_\mathrm{CJ}`$, ja riittävän suuri kaarevuus johtaa detonaation sammumiseen — ns. kriittisen halkaisijan ilmiö.)*

### 1.5 Yksiulotteisen ZND-mallin rajoitukset ja 3D-solurakenne

Vaikka 1D-ZND-malli antaa korvaamattoman perustan detonaation termodynaamiselle ja kemialliselle pituusskaalalle, kokeet ja lineaariset stabiilisuusanalyysit (Erpenbeck 1962; Lee & Stewart 1990) osoittavat, että lähes kaikki todelliset kaasudetonaatiot ovat **hydrodynaamisesti epästabiileja** tasomaisessa 1D-muodossa:

- **Epästabiilisuusmekanismi:** Kun pelkistetty aktivointienergia $`\theta = E_a / (R_u T_\mathrm{vN})`$ ylittää matalan kriittisen kynnyksen (tyypillisesti $`\theta \gtrsim 4\text{--}5`$ kun $`\gamma \approx 1{,}2\text{--}1{,}4`$, kun taas reaalisten hiilivety- ja vetyseosten $`\theta \sim 5\text{--}15`$), pienikin häiriö iskuaallon nopeudessa muuttaa von Neumannin lämpötilaa $`T_\mathrm{vN}`$. Arrheniuksen eksponentiaalisen lämpötilariippuvuuden vuoksi induktioaika $`\tau_\mathrm{ind} \propto \exp(E_a/(R_u T_\mathrm{vN}))`$ muuttuu voimakkaasti, jolloin eksoterminen reaktiovyöhyke siirtyy äkillisesti eteen- tai taaksepäin ja lähettää aliäänisen vyöhykkeen ($`M < 1`$) läpi voimakkaita akustisia puristus- ja harvennusaaltoja takaisin johtavaan iskuun vahvistaen häiriötä.
- **Pitkittäiset ja poikittaiset moodit:** 1D-rajoitteessa epästabiilisuus tuottaa jaksollisesti sykkiviä tai laukkaavia (*pulsating / galloping*) detonaatioita. Moniulotteisessa (2D/3D) virtauksessa poikittaiset häiriöt kasvavat epälineaarisiksi **poikittaisiksi iskuaalloiksi** (*transverse waves*), jotka pyyhkivät edestakaisin pääiskurintaman poikki.
- **Kolmoispisteet ja 3D-detonaatiosolut:** Tasainen iskurintama hajoaa vuorovaikuttavaksi verkostoksi, joka koostuu vuorottelevista paikallisesti yliavusteisista **Machin varsista** (*Mach stems*, paikallisesti $`D_\mathrm{loc} > D_\mathrm{CJ}`$), heikentyvistä **tulevista iskuista** (*incident shocks*, $`D_\mathrm{loc} < D_\mathrm{CJ}`$) sekä näitä yhdistävistä poikittaisista iskuista. Kolmen iskuaallon leikkauspisteet muodostavat **kolmoispisteitä** (*triple points*), joiden takana syntyy voimakkaita leikkaus- eli **liukupintoja** (*slip lines*, Kelvin–Helmholtz-epästabiilisuus) ja pyörteisyyttä. Kolmoispisteiden radat piirtävät nokilevyihin (*soot foils*) säännöllisen tai epäsäännöllisen vinoneliömäisen **solukuvion** (*detonation cells*), jonka ominaisleveys on $`\Lambda_\mathrm{cell}`$ (tyypillisesti $`\Lambda_\mathrm{cell} \sim 10\text{--}100\,\ell_\mathrm{ind}`$).
- **Keskiarvoistetun CJ-nopeuden kestävyys:** Huolimatta siitä, että paikalliset huippupaineet kolmoispisteiden törmäyksissä ylittävät reilusti 1D-arvon $`p_\mathrm{vN}`$ ja palamattomia kaasutaskuja jää palamaan turbulenttisesti rintaman taakse, riittävän leveässä kanavassa (halkaisija $`d \gg \Lambda_\mathrm{cell}`$) etenevän soludetonaation **avaruus- ja aikakeskiarvoistettu nopeus** vastaa silti 1D-tasapainon CJ-nopeutta $`D_\mathrm{CJ}`$ tyypillisesti $`1\text{--}2\;\%`$ tarkkuudella. Syynä on globaali massan, liikemäärän ja energian säilyminen koko hydrodynaamisen paksuuden ylittävän kontrollitilavuuden yli.

---

## 2. Rankine–Hugoniot-hyppyehtoyhtälöt

### 2.1 Säilymislait aaltokoordinaatistossa

Tarkastellaan stationaarista tasomaista epäjatkuvuutta (tai koko reaktiovyöhykkeen ylittävää kontrollitilavuutta alkutilan $`1`$ ja tasapainotilan $`2`$ välillä) aaltoon sidotussa koordinaatistossa ($`u_1 = D > 0`$, $`u_2 = D - w_2 > 0`$). Kolme eksaktia integraalimuotoista säilymislakia (ilman ulkoisia voimia tai seinämähäviöitä) ovat:

1. **Massan säilyminen (massavirran tiheys $`\dot{m}`$):**

   $`\displaystyle \rho_1 u_1 = \rho_2 u_2 \equiv \dot{m} = \rho_1 D \quad \Longleftrightarrow \quad \frac{u_1}{v_1} = \frac{u_2}{v_2} = \dot{m}.`$

2. **Liikemäärän säilyminen:**

   $`\displaystyle p_1 + \rho_1 u_1^2 = p_2 + \rho_2 u_2^2.`$

3. **Energian säilyminen (kokonaisentalpian säilyminen):**

   $`\displaystyle h_1 + \frac{1}{2} u_1^2 = h_2 + \frac{1}{2} u_2^2 \quad \Longleftrightarrow \quad e_1 + p_1 v_1 + \frac{1}{2} u_1^2 = e_2 + p_2 v_2 + \frac{1}{2} u_2^2.`$

Laboratoriokoordinaatistossa ($`w_1 = 0`$, $`u_1 = D`$, $`u_2 = D - w_2`$) samat hyppyehdot kirjoitetaan muotoon $`\rho_1 D = \rho_2 (D - w_2)`$, $`p_2 - p_1 = \rho_1 D w_2`$ sekä $`h_2 - h_1 = D w_2 - \frac{1}{2} w_2^2`$.

### 2.2 Rayleighin suoran johtaminen

Massan säilymisestä $`u = \dot{m} v`$ (kaikissa stationaarisen 1D-aallon välitiloissa $`(p, v)`$, erityisesti tiloissa $`1`$ ja $`2`$). Koska $`\rho u^2 = (\rho u) u = \dot{m}^2 v`$, liikemäärän säilymisyhtälö antaa suoraan:

```math
p + \dot{m}^2 v = p_1 + \dot{m}^2 v_1 \quad \Longrightarrow \quad \frac{p - p_1}{v_1 - v} = \dot{m}^2 = (\rho_1 D)^2 = \frac{D^2}{v_1^2}.
```

Tämä on **Rayleighin suoran** (*Rayleigh line*) yhtälö $`(v, p)`$-tasossa. Se on alkupisteen $`O = (v_1, p_1)`$ kautta kulkeva suora, jonka kulmakerroin on vakio ja fysikaalisille reaalisille aalloille ($`\dot{m}^2 > 0`$) aina negatiivinen:

```math
\left(\frac{\mathrm{d}p}{\mathrm{d}v}\right)_\mathcal{R} = -\dot{m}^2 = -(\rho_1 D)^2 < 0.
```

Mitä jyrkempi Rayleighin suora on, sitä suurempi on aallon etenemisnopeus $`D`$. Yhdistämällä $`u_1 = \dot{m} v_1`$ ja $`u_2 = \dot{m} v_2`$ saadaan suoraan kinemaattiset nopeusyhtälöt tilapisteiden $`(v_1, p_1)`$ ja $`(v_2, p_2)`$ avulla:

```math
u_1^2 = D^2 = v_1^2 \frac{p_2 - p_1}{v_1 - v_2}, \qquad u_2^2 = v_2^2 \frac{p_2 - p_1}{v_1 - v_2}, \qquad w_2^2 = (u_1 - u_2)^2 = (p_2 - p_1)(v_1 - v_2),
```

missä laboratoriokoordinaatiston hiukkasnopeuden merkki on $`w_2 = \mathrm{sgn}(v_1 - v_2)\sqrt{(p_2 - p_1)(v_1 - v_2)}`$.

### 2.3 Hugoniot'n käyrän (Crussardin käyrän) johtaminen

Eliminoidaan nopeudet $`u_1`$ ja $`u_2`$ energian säilymisyhtälöstä käyttämällä relaatioita $`u_1 = \dot{m} v_1`$, $`u_2 = \dot{m} v_2`$ ja $`\dot{m}^2 (v_1 - v_2) = p_2 - p_1`$:

```math
h_2 - h_1 = \frac{1}{2}(u_1^2 - u_2^2) = \frac{1}{2}\dot{m}^2 (v_1^2 - v_2^2) = \frac{1}{2}\dot{m}^2 (v_1 - v_2)(v_1 + v_2) = \frac{1}{2}(p_2 - p_1)(v_1 + v_2).
```

Tämä on **Rankine–Hugoniot-yhtälön entalpiamuoto**:

```math
h_2 - h_1 = \frac{1}{2}(p_2 - p_1)(v_1 + v_2).
```

Muunnetaan sisäenergiamuotoon sijoittamalla $`h_2 - h_1 = (e_2 - e_1) + (p_2 v_2 - p_1 v_1)`$:

```math
\begin{aligned}
e_2 - e_1 &= \frac{1}{2}(p_2 v_1 + p_2 v_2 - p_1 v_1 - p_1 v_2) - p_2 v_2 + p_1 v_1 \\
&= \frac{1}{2}(p_1 v_1 - p_1 v_2 + p_2 v_1 - p_2 v_2) = \frac{1}{2}(p_1 + p_2)(v_1 - v_2).
\end{aligned}
```

Tämä on **Rankine–Hugoniot-yhtälön sisäenergiamuoto**:

```math
e_2 - e_1 = \frac{1}{2}(p_1 + p_2)(v_1 - v_2).
```

**Geometrinen tulkinta:** Oikea puoli $`\frac{1}{2}(p_1 + p_2)(v_1 - v_2)`$ on täsmälleen $`(v, p)`$-tasossa pisteet $`(v_1, p_1)`$ ja $`(v_2, p_2)`$ yhdistävän suoran Rayleigh-jänteen alle jäävän puolisuunnikkaan pinta-ala. Normaalille kaasulle, jonka isentropi on kupera ($`(\partial^2 p/\partial v^2)_s > 0`$), puristussuunnassa ($`v_2 < v_1`$) tämä puolisuunnikkaan ala on aidosti suurempi kuin isentrooppinen puristustyö $`-\int_{v_1}^{v_2} p_s\,\mathrm{d}v`$, mikä heijastaa suoraan iskuaallon dissipatiivista entropiantuottoa ($`\Delta s > 0`$).

Huomaa, että Hugoniot'n yhtälö on puhtaasti termodynaaminen relaatio lopputilan $`(v_2, p_2)`$ ja alkutilan $`(v_1, p_1)`$ välillä ilman nopeusmuuttujia. Kun siihen yhdistetään tilanyhtälö $`e_2 = e(p_2, v_2, \lambda)`$, se määrittää $`(v, p)`$-tasossa yksiparametrisen **Hugoniot'n käyrän** $`\mathcal{H}(\lambda)`$.

### 2.4 Suljetun muodon ratkaisut ideaali-/polytrooppiselle kaasulle ja von Neumannin piikki

Sijoitetaan polytrooppisen kaasun sisäenergia $`e_1 = \frac{p_1 v_1}{\gamma - 1}`$ ja $`e_2 = \frac{p_2 v_2}{\gamma - 1} - q`$ sisäenergiamuodon Hugoniot-yhtälöön ja siirrytään dimensiottomiin muuttujiin $`\Pi = p_2 / p_1`$, $`\mathcal{V} = v_2 / v_1`$ ja $`\tilde{q} = q / (p_1 v_1)`$:

```math
\frac{1}{\gamma - 1}(\Pi \mathcal{V} - 1) - \tilde{q} = \frac{1}{2}(1 + \Pi)(1 - \mathcal{V}).
```

Kertomalla puolittain tekijällä $`2(\gamma - 1)`$ ja ryhmittelemällä termit saadaan **suorakulmaisen hyperbelin muoto**:

```math
\left(\Pi + \frac{\gamma - 1}{\gamma + 1}\right)\!\left(\mathcal{V} - \frac{\gamma - 1}{\gamma + 1}\right) = \frac{4\gamma}{(\gamma + 1)^2} + \frac{2(\gamma - 1)}{\gamma + 1}\,\tilde{q}.
```

Eksplisiittiset ratkaisut paineelle ja ominaistilavuudelle (merkiten $`a \equiv \frac{\gamma + 1}{\gamma - 1}`$):

```math
\Pi(\mathcal{V}) = \frac{\frac{\gamma + 1}{\gamma - 1} - \mathcal{V} + 2\tilde{q}}{\frac{\gamma + 1}{\gamma - 1}\,\mathcal{V} - 1}, \qquad \mathcal{V}(\Pi) = \frac{\frac{\gamma + 1}{\gamma - 1} + \Pi + 2\tilde{q}}{\frac{\gamma + 1}{\gamma - 1}\,\Pi + 1}.
```

**Hyperbelin geometriset ominaisuudet:**
- **Pystyasymptootti** ($`\Pi \to \infty`$, maksimaalinen puristuvuus): $`\mathcal{V}_\mathrm{min} = \frac{\gamma - 1}{\gamma + 1}`$, eli maksimitiheyssuhde $`\frac{\rho_2}{\rho_1} \to \frac{\gamma + 1}{\gamma - 1}`$ (esim. $`6`$ kun $`\gamma = 1{,}4`$), **riippumatta** lämpöarvosta $`q`$.
- **Vaaka-asymptootti** ($`\mathcal{V} \to \infty`$): $`\Pi_\mathrm{asymp} = -\frac{\gamma - 1}{\gamma + 1} < 0`$. Fysikaalinen nollapaineraja $`\Pi = 0`$ saavutetaan äärellisessä pisteessä $`C`$: $`\mathcal{V}_C = \frac{\gamma + 1}{\gamma - 1} + 2\tilde{q}`$.
- **Iskuhugoniot ($`q = 0`$) vs. tasapaino-/Crussardin Hugoniot ($`q > 0`$):**
  - Kun $`q = 0`$ (**inertti iskuhugoniot**), hyperbeli kulkee tarkasti alkutilan $`O = (1, 1)`$ kautta ja tiheyssuhde palautuu klassiseen Rankine–Hugoniot-iskuyhtälöön $`\frac{\rho_2}{\rho_1} = \frac{(\gamma+1)\Pi + (\gamma-1)}{(\gamma-1)\Pi + (\gamma+1)}`$.
  - Kun $`q > 0`$ (**eksoterminen tasapaino-/tuotehugoniot** eli *Crussardin käyrä*), oikean puolen vakio kasvaa termillä $`\frac{2(\gamma-1)}{\gamma+1}\tilde{q} > 0`$, joten käyrä siirtyy $`(v, p)`$-tasossa kauttaaltaan alkutilan $`O = (1, 1)`$ ylä- ja oikealle puolelle leikaten vakiotilavuussuoran $`\mathcal{V} = 1`$ **isokoorisessa pisteessä** $`A`$: $`\Pi_A = 1 + (\gamma - 1)\tilde{q} = 1 + q/(c_v T_1)`$ ja vakiopainesuoran $`\Pi = 1`$ **isobaarisessa pisteessä** $`B`$: $`\mathcal{V}_B = 1 + \frac{\gamma - 1}{\gamma}\tilde{q} = 1 + q/(c_p T_1)`$.

**Inertin iskuaallon (von Neumannin piikin) hyppyehdot ja suhde $`p_\mathrm{vN} / p_\mathrm{CJ} \approx 2`$:**
Kun detonaatio etenee Mach-luvulla $`M_1 = D / c_1 > 1`$, johtava inertti iskuaalto ($`q = 0`$) leikkaa Rayleighin suoran $`\Pi = 1 + \gamma M_1^2 (1 - \mathcal{V})`$ **von Neumannin piikissä**:

```math
\Pi_\mathrm{vN} = \frac{p_\mathrm{vN}}{p_1} = \frac{2\gamma M_1^2 - (\gamma - 1)}{\gamma + 1}, \qquad \mathcal{V}_\mathrm{vN} = \frac{v_\mathrm{vN}}{v_1} = \frac{(\gamma - 1) M_1^2 + 2}{(\gamma + 1) M_1^2},
```

```math
\frac{T_\mathrm{vN}}{T_1} = \Pi_\mathrm{vN}\mathcal{V}_\mathrm{vN} = \frac{\left[2\gamma M_1^2 - (\gamma - 1)\right]\left[(\gamma - 1) M_1^2 + 2\right]}{(\gamma + 1)^2 M_1^2}, \qquad M_\mathrm{vN}^2 = \frac{(\gamma - 1) M_1^2 + 2}{2\gamma M_1^2 - (\gamma - 1)}.
```

Kuten luvussa 3.4 johdetaan, CJ-tilassa ($`M_1 = M_\mathrm{CJ}`$, $`M_2 = 1`$) pätee eksaktisti

```math
\Pi_\mathrm{CJ} = \frac{p_\mathrm{CJ}}{p_1} = \frac{1 + \gamma M_\mathrm{CJ}^2}{\gamma + 1}, \qquad \mathcal{V}_\mathrm{CJ} = \frac{v_\mathrm{CJ}}{v_1} = \frac{1 + \gamma M_\mathrm{CJ}^2}{(\gamma + 1) M_\mathrm{CJ}^2}.
```

Vertaamalla von Neumannin ja CJ-tilan hyppyjä huomataan huomattava **eksakti keskipiste- ja ylipainelause**, joka pätee vakio-$`\gamma`$-polytrooppiselle kaasulle kaikilla äärellisillä Mach-luvuilla $`M_\mathrm{CJ} > 1`$:

```math
\Pi_\mathrm{vN} - 1 = \frac{2\gamma (M_\mathrm{CJ}^2 - 1)}{\gamma + 1} = 2(\Pi_\mathrm{CJ} - 1) \quad \Longleftrightarrow \quad p_\mathrm{vN} - p_1 = 2(p_\mathrm{CJ} - p_1),
```

```math
1 - \mathcal{V}_\mathrm{vN} = \frac{2(M_\mathrm{CJ}^2 - 1)}{(\gamma + 1) M_\mathrm{CJ}^2} = 2(1 - \mathcal{V}_\mathrm{CJ}) \quad \Longleftrightarrow \quad v_1 - v_\mathrm{vN} = 2(v_1 - v_\mathrm{CJ}), \qquad w_\mathrm{vN} = 2\,w_\mathrm{CJ}.
```

Geometrisesti **CJ-piste $`J_+`$ on täsmälleen alkutilan $`O`$ ja von Neumannin piikin $`\mathrm{vN}`$ välisen Rayleigh-janan keskipiste!** Absoluuttisten paineiden suhde on siten eksaktisti:

```math
\frac{p_\mathrm{vN}}{p_\mathrm{CJ}} = \frac{2\gamma M_\mathrm{CJ}^2 - (\gamma - 1)}{1 + \gamma M_\mathrm{CJ}^2} = 2 - \frac{\gamma + 1}{1 + \gamma M_\mathrm{CJ}^2} = 2 - \frac{p_1}{p_\mathrm{CJ}}.
```

**Vahvan iskun rajalla** ($`M_\mathrm{CJ} \gg 1`$, eli $`p_\mathrm{CJ} \gg p_1`$):

```math
\lim_{M_\mathrm{CJ} \to \infty} \frac{p_\mathrm{vN}}{p_\mathrm{CJ}} = 2
```

täysin riippumatta adiabaattivakiosta $`\gamma`$! Tyypillisille kaasudetonaatioille ($`M_\mathrm{CJ} \approx 5\text{--}6`$, $`\gamma = 1{,}4`$) saadaan jo $`p_\mathrm{vN} / p_\mathrm{CJ} \approx 1{,}93\text{--}1{,}95 \approx 2`$.

*(Kaksi-$`\gamma`$-yleistys: Jos reagoimattoman kaasun adiabaattivakio on $`\gamma_1`$ ja kuumien palamistuotteiden $`\gamma_2 < \gamma_1`$ värähtelyvirittymisen ja dissosiaation takia, vahvan iskun rajalla $`p_\mathrm{vN} \approx \frac{2}{\gamma_1 + 1}\rho_1 D_\mathrm{CJ}^2`$, $`p_\mathrm{CJ} \approx \frac{1}{\gamma_2 + 1}\rho_1 D_\mathrm{CJ}^2`$ ja $`D_\mathrm{CJ}^2 \approx 2(\gamma_2^2 - 1)q`$, jolloin $`\frac{p_\mathrm{vN}}{p_\mathrm{CJ}} \to 2\frac{\gamma_2 + 1}{\gamma_1 + 1}`$, mikä on tyypillisesti $`\approx 1{,}8\text{--}1{,}9`$ kun $`\gamma_1 \approx 1{,}4`$ ja $`\gamma_2 \approx 1{,}2`$.)*

Lisäksi lämpötilasuhteen eksakti vahvan iskun raja-arvo seuraa suoraan suhteista $`T_\mathrm{CJ}/T_1 \sim \frac{\gamma^2 M_\mathrm{CJ}^2}{(\gamma+1)^2}`$ ja $`T_\mathrm{vN}/T_1 \sim \frac{2\gamma(\gamma-1)M_\mathrm{CJ}^2}{(\gamma+1)^2}`$:

```math
\lim_{M_\mathrm{CJ} \to \infty} \frac{T_\mathrm{CJ}}{T_\mathrm{vN}} = \frac{\gamma}{2(\gamma - 1)} = 1 + \frac{2 - \gamma}{2(\gamma - 1)}
```

(esim. $`1{,}75`$ kun $`\gamma = 1{,}4`$, ja $`1{,}25`$ kun $`\gamma = 5/3`$). Tämä raja-arvo ylittää yhden ($`T_\mathrm{CJ} > T_\mathrm{vN}`$) **jos ja vain jos** $`1 < \gamma < 2`$, mikä toteutuu kaikille ideaalikaasuille (kineettisen kaasuteorian mukaan $`\gamma \le 5/3 < 2`$), mutta kääntyy ($`T_\mathrm{CJ} < T_\mathrm{vN}`$) jäykille polytrooppisille tilanyhtälöille, joilla $`\gamma > 2`$. Äärellisellä Mach-luvulla $`M_\mathrm{CJ}`$ eksakti tekijöihinjako

```math
(\gamma + 1)^2 M_\mathrm{CJ}^2 \,\frac{T_\mathrm{CJ} - T_\mathrm{vN}}{T_1} = \left(M_\mathrm{CJ}^2 - 1\right)\!\left[\gamma(2 - \gamma) M_\mathrm{CJ}^2 - (2\gamma - 1)\right]
```

osoittaa, että $`T_\mathrm{CJ} > T_\mathrm{vN}`$ pätee tarkalleen silloin kun $`1 < \gamma < 2`$ ja $`M_\mathrm{CJ}^2 > \frac{2\gamma - 1}{\gamma(2 - \gamma)}`$ (esim. $`M_\mathrm{CJ} > 1{,}464`$ kun $`\gamma = 1{,}4`$).

---

## 3. Chapman–Jouguet-piste (CJ-piste)

### 3.1 Geometrinen sivuamisehto $`(v, p)`$-tasossa

Stationaarisen aallon lopputilan $`(v_2, p_2)`$ on kuuluttava samanaikaisesti sekä Rayleighin suoralle $`\mathcal{R}`$ että tasapainohugoniot-käyrälle $`\mathcal{H}`$. Vaihtelemalla aallon nopeutta $`D`$ Rayleighin suora kääntyy alkupisteen $`O = (v_1, p_1)`$ ympäri kulmakertoimella $`-\dot{m}^2 = -(\rho_1 D)^2`$:
- **Ylemmällä detonaatiohaaralla** ($`p_2 > p_1`$, $`v_2 < v_1`$) on olemassa yksikäsitteinen **pienin mahdollinen detonaationopeus** $`D_{\mathrm{CJ},+}`$ (pienin negatiivisen kulmakertoimen itseisarvo), jolla Rayleighin suora **sivuaa** Hugoniot'n käyrää **ylemmässä CJ-pisteessä** $`J_+`$. Nopeuksilla $`D < D_{\mathrm{CJ},+}`$ suora ei leikkaa detonaatiohaaraa lainkaan; nopeuksilla $`D > D_{\mathrm{CJ},+}`$ leikkauspisteitä on kaksi: **vahva (yliavusteinen)** detonaatio $`S`$ (suurempi paine, pienempi tilavuus) ja **heikko** detonaatio $`W`$ (pienempi paine, suurempi tilavuus).
- **Alemmalla deflagraatiohaaralla** ($`p_2 < p_1`$, $`v_2 > v_1`$) on vastaavasti yksikäsitteinen **suurin mahdollinen deflagraationopeus** $`D_{\mathrm{CJ},-}`$, jolla Rayleighin suora sivuaa Hugoniot'n käyrää **alemmassa CJ-pisteessä** $`J_-`$.

### 3.2 Yleisen tilanyhtälön todistus: entropian ääriarvo ja ääninopeusehto ($`M_2 = 1`$)

Todistetaan seuraavat perustulokset **mielivaltaiselle normaalille tilanyhtälölle** (olettamatta ideaalikaasua), jonka isentropit ovat kuperia ($`(\partial^2 p / \partial v^2)_s > 0`$) ja Grüneisenin parametri $`\Gamma \equiv \frac{v}{T}\left(\frac{\partial p}{\partial s}\right)_v = \frac{v}{c_v}\left(\frac{\partial p}{\partial T}\right)_v > 0`$.

#### Vaihe 1: Entropian ensimmäinen derivaatta ja sivuaminen
Differentioidaan tasapainohugoniot'n yhtälö $`e - e_1 = \frac{1}{2}(p_1 + p)(v_1 - v)`$ pitkin tasapainokäyrää $`\mathcal{H}`$ (alkutila $`(v_1, p_1, e_1)`$ kiinnitettynä; jätetään lopputilan alaindeksi $`2`$ selkeyden vuoksi pois):

```math
\mathrm{d}e = \frac{1}{2}(v_1 - v)\,\mathrm{d}p - \frac{1}{2}(p_1 + p)\,\mathrm{d}v.
```

Kemiallisessa tasapainossa Gibbsin fundamentaalirelaatio ($`\sum \mu_i \mathrm{d}Y_i = 0`$) on $`T\,\mathrm{d}s = \mathrm{d}e + p\,\mathrm{d}v`$. Sijoittamalla $`\mathrm{d}e`$ saadaan:

```math
T\,\mathrm{d}s = \frac{1}{2}(v_1 - v)\,\mathrm{d}p + \frac{1}{2}(p - p_1)\,\mathrm{d}v.
```

Jakamalla termillä $`\mathrm{d}v`$ ja tunnistamalla Rayleighin suoran kulmakerroin $`\left(\frac{\mathrm{d}p}{\mathrm{d}v}\right)_\mathcal{R} = \frac{p - p_1}{v - v_1} = -\dot{m}^2`$ saadaan (kaikille $`v \ne v_1`$):

```math
T\left(\frac{\mathrm{d}s}{\mathrm{d}v}\right)_\mathcal{H} = \frac{1}{2}(v_1 - v)\left[\left(\frac{\mathrm{d}p}{\mathrm{d}v}\right)_\mathcal{H} - \left(\frac{\mathrm{d}p}{\mathrm{d}v}\right)_\mathcal{R}\right]. \qquad \text{(3.1)}
```

**Johtopäätös 1:** Koska $`T > 0`$ ja $`v \ne v_1`$, Rayleighin suora sivuaa Hugoniot'n käyrää **jos ja vain jos** entropia on stationaarinen Hugoniot'n käyrää pitkin:

```math
\left(\frac{\mathrm{d}p}{\mathrm{d}v}\right)_\mathcal{H} = \left(\frac{\mathrm{d}p}{\mathrm{d}v}\right)_\mathcal{R} \quad \Longleftrightarrow \quad \left(\frac{\mathrm{d}s}{\mathrm{d}v}\right)_\mathcal{H} = 0.
```

#### Vaihe 2: Ääninopeusehto ($`M_2 = 1`$, $`u_2 = c_2`$) ja yleinen entropia–Mach-identiteetti
Kirjoitetaan paine tilafunktiona $`p = p(v, s)`$ kemiallisessa tasapainossa ja differentioidaan pitkin Hugoniot'n käyrää $`\mathcal{H}`$:

```math
\left(\frac{\mathrm{d}p}{\mathrm{d}v}\right)_\mathcal{H} = \left(\frac{\partial p}{\partial v}\right)_s + \left(\frac{\partial p}{\partial s}\right)_v \left(\frac{\mathrm{d}s}{\mathrm{d}v}\right)_\mathcal{H}. \qquad \text{(3.2)}
```

Koska tasapainoäänennopeus täyttää $`\left(\frac{\partial p}{\partial v}\right)_s = -\rho^2 c^2 = -\frac{c^2}{v^2}`$ ja Grüneisenin parametrin määritelmän mukaan $`\left(\frac{\partial p}{\partial s}\right)_v = \frac{\Gamma T}{v}`$, sijoittamalla yhtälö (3.2) yhtälöön (3.1) ja siirtämällä $`\left(\frac{\mathrm{d}s}{\mathrm{d}v}\right)_\mathcal{H}`$-termit vasemmalle saadaan eksakti **yleinen entropia–Mach-identiteetti** (joka pätee jokaisessa tasapainohugoniot'n pisteessä):

```math
T\left[1 - \frac{\Gamma}{2}\left(\frac{v_1}{v_2} - 1\right)\right]\left(\frac{\mathrm{d}s}{\mathrm{d}v}\right)_\mathcal{H} = \frac{1}{2}(v_1 - v_2)\left[\left(\frac{\partial p}{\partial v}\right)_s - \left(\frac{\mathrm{d}p}{\mathrm{d}v}\right)_\mathcal{R}\right] = \frac{c_2^2}{2 v_2^2}(v_1 - v_2)\left(M_2^2 - 1\right), \qquad \text{(3.3)}
```

missä käytettiin suhdetta $`\left(\frac{\partial p}{\partial v}\right)_s - \left(\frac{\mathrm{d}p}{\mathrm{d}v}\right)_\mathcal{R} = -\frac{c_2^2}{v_2^2} - \left(-\frac{u_2^2}{v_2^2}\right) = \frac{c_2^2}{v_2^2}(M_2^2 - 1)`$.

**Johtopäätös 2 (ääninopeusehto):** Molemmissa CJ-sivuamispisteissä $`\left(\frac{\mathrm{d}s}{\mathrm{d}v}\right)_\mathcal{H} = 0`$, jolloin yhtälöstä (3.2) seuraa, että **Rayleighin suora, Hugoniot'n käyrä ja tasapainoisentropi sivuavat kaikki toisiaan CJ-pisteessä**, ja yhtälöstä (3.3) seuraa välittömästi:

```math
M_2 = \frac{u_2}{c_2} = 1 \quad \Longleftrightarrow \quad u_2 = c_2 \quad \text{(aaltokoordinaatistossa)} \quad \Longleftrightarrow \quad w_2 + c_2 = D \quad \text{(laboratoriokoordinaatistossa)}.
```

#### Vaihe 3: Toinen derivaatta — entropian minimi ($`J_+`$) ja maksimi ($`J_-`$)
Differentioidaan yhtälö (3.1) uudelleen $`v`$:n suhteen pitkin käyrää $`\mathcal{H}`$ ja sijoitetaan CJ-pisteeseen, jossa sekä $`\left(\frac{\mathrm{d}s}{\mathrm{d}v}\right)_\mathcal{H} = 0`$ että $`\left(\frac{\mathrm{d}p}{\mathrm{d}v}\right)_\mathcal{H} = \frac{p - p_1}{v - v_1}`$:
- Sekantin kulmakertoimen derivaatta häviää identtisesti CJ-pisteessä:

  $`\displaystyle \frac{\mathrm{d}}{\mathrm{d}v}\left(\frac{p - p_1}{v - v_1}\right)_\mathcal{H}\Bigg|_\mathrm{CJ} = \frac{(\mathrm{d}p/\mathrm{d}v)_\mathcal{H}(v - v_1) - (p - p_1)}{(v - v_1)^2}\Bigg|_\mathrm{CJ} = 0.`$

- Täten yhtälön (3.1) derivaatta supistuu muotoon

  $`\displaystyle T\left(\frac{\mathrm{d}^2 s}{\mathrm{d}v^2}\right)_\mathcal{H}\Bigg|_\mathrm{CJ} = \frac{1}{2}(v_1 - v_\mathrm{CJ})\left(\frac{\mathrm{d}^2 p}{\mathrm{d}v^2}\right)_\mathcal{H}\Bigg|_\mathrm{CJ}.`$

- Differentioimalla vastaavasti yhtälö (3.2) ja sijoittamalla $`\left(\frac{\mathrm{d}s}{\mathrm{d}v}\right)_\mathcal{H} = 0`$ saadaan $`\left(\frac{\mathrm{d}^2 p}{\mathrm{d}v^2}\right)_\mathcal{H}\big|_\mathrm{CJ} = \left(\frac{\partial^2 p}{\partial v^2}\right)_s\big|_\mathrm{CJ} + \frac{\Gamma T}{v_\mathrm{CJ}}\left(\frac{\mathrm{d}^2 s}{\mathrm{d}v^2}\right)_\mathcal{H}\big|_\mathrm{CJ}`$.

Yhdistämällä nämä kaksi yhtälöä saadaan **eksakti toisen derivaatan lause**:

```math
T\left[1 - \frac{\Gamma}{2}\left(\frac{v_1}{v_\mathrm{CJ}} - 1\right)\right]\left(\frac{\mathrm{d}^2 s}{\mathrm{d}v^2}\right)_\mathcal{H}\Bigg|_\mathrm{CJ} = \frac{1}{2}(v_1 - v_\mathrm{CJ})\left(\frac{\partial^2 p}{\partial v^2}\right)_s\Bigg|_\mathrm{CJ}. \qquad \text{(3.4)}
```

Tarkistetaan vasemman puolen hakasulkeen merkki:
- Polytrooppisessa kaasussa $`\Gamma = \gamma - 1`$. Koska koko fysikaalisella Hugoniot'n käyrällä $`v / v_1 > \frac{\gamma - 1}{\gamma + 1}`$, pätee $`\frac{v_1}{v} - 1 < \frac{2}{\gamma - 1} \implies 1 - \frac{\Gamma}{2}\left(\frac{v_1}{v} - 1\right) > 0`$ kaikkialla (erityisesti ylemmässä CJ-pisteessä $`\frac{v_1}{v_{\mathrm{CJ},+}} < \frac{\gamma+1}{\gamma}`$, joten hakasulje on aina $`> \frac{\gamma+1}{2\gamma} > \frac{1}{2} > 0`$, ja alemmassa CJ-pisteessä $`v_{\mathrm{CJ},-} > v_1`$, joten hakasulje on $`> 1 > 0`$). Yleisillä normaaleilla kaasuilla ja tiiviillä väliaineilla hakasulje on vastaavasti positiivinen kaikkialla stabiililla Hugoniot'n haaralla.

Koska $`T > 0`$, hakasulje $`> 0`$ ja isentropin kuperuusehto $`\left(\frac{\partial^2 p}{\partial v^2}\right)_s > 0`$ pätee, $`\left(\frac{\mathrm{d}^2 s}{\mathrm{d}v^2}\right)_\mathcal{H}\big|_\mathrm{CJ}`$:n merkki määräytyy täysin tekijästä $`(v_1 - v_\mathrm{CJ})`$:
- **Ylempi CJ-piste ($`J_+`$, detonaatio):** $`v_1 - v_{\mathrm{CJ},+} > 0 \implies \left(\frac{\mathrm{d}^2 s}{\mathrm{d}v^2}\right)_\mathcal{H}\big|_{J_+} > 0 \implies`$ **entropian aito paikallinen (ja haaran globaali) MINIMI** ylemmällä detonaatiohaaralla!
- **Alempi CJ-piste ($`J_-`$, deflagraatio):** $`v_1 - v_{\mathrm{CJ},-} < 0 \implies \left(\frac{\mathrm{d}^2 s}{\mathrm{d}v^2}\right)_\mathcal{H}\big|_{J_-} < 0 \implies`$ **entropian aito paikallinen (ja haaran globaali) MAKSIMI** alemmalla deflagraatiohaaralla!

Lisäksi identiteetistä (3.3) seuraa välittömästi lopputilan Mach-luvun $`M_2`$ luokittelu kaikilla neljällä osahaaralla:
- **Vahva detonaatio** ($`v_2 < v_{\mathrm{CJ},+}`$): $`(\mathrm{d}s/\mathrm{d}v)_\mathcal{H} < 0`$, $`v_1 - v_2 > 0 \implies M_2 < 1`$ (aliääninen).
- **Heikko detonaatio** ($`v_{\mathrm{CJ},+} < v_2 < v_1`$): $`(\mathrm{d}s/\mathrm{d}v)_\mathcal{H} > 0`$, $`v_1 - v_2 > 0 \implies M_2 > 1`$ (yliääninen).
- **Heikko deflagraatio** ($`v_B < v_2 < v_{\mathrm{CJ},-}`$): $`(\mathrm{d}s/\mathrm{d}v)_\mathcal{H} > 0`$, $`v_1 - v_2 < 0 \implies M_2 < 1`$ (aliääninen).
- **Vahva deflagraatio** ($`v_2 > v_{\mathrm{CJ},-}`$): $`(\mathrm{d}s/\mathrm{d}v)_\mathcal{H} < 0`$, $`v_1 - v_2 < 0 \implies M_2 > 1`$ (yliääninen).

### 3.3 Vahva vs. heikko detonaatio ja miksi tueton tasodetonaatio valitsee CJ-nopeuden

Miksi itsenäisesti etenevä, takaapäin tukematon tasomainen detonaatio (esim. putkessa, jonka takapää on suljettu tai avoin) valitsee aina juuri nopeuden $`D_\mathrm{CJ}`$ eikä mitään suurempaa nopeutta $`D > D_\mathrm{CJ}`$?

1. **Vahva (yliavusteinen) detonaatio ($`D > D_\mathrm{CJ}`$, $`p_2 > p_\mathrm{CJ}`$, $`M_2 < 1`$):**
   Vahvan detonaation takana virtaus on **aliäänistä** aaltorintamaan nähden ($`u_2 < c_2`$), mikä tarkoittaa laboratoriokoordinaatistossa, että eteenpäin etenevien akustisten karakteristikkojen ($`C_+`$-aaltojen) nopeus ylittää detonaation nopeuden:

   $`\displaystyle w_2 + c_2 = (D - u_2) + c_2 = D + (c_2 - u_2) > D.`$

   Niinpä takarajaehtojen (esim. levossa oleva takaseinä $`w = 0`$ tai vapaa laajeneminen) synnyttämät **harvennusaallot** (Taylorin aalto) saavuttavat etenevän vahvan detonaatiorintaman, tunkeutuvat reaktiovyöhykkeeseen, pudottavat painetta iskun takana ja hidastavat aaltorintamaa. Tämä heikentyminen jatkuu täsmälleen siihen saakka, kunnes $`w_2 + c_2 = D`$ eli $`M_2 = 1`$ — **CJ-pisteeseen**! Äänitason synnyttyä $`C_+`$-karakteristikat eivät enää saavuta reaktiovyöhykettä, joten CJ-detonaatio on akustisesti eristetty takarajasta ja jatkaa etenemistään itseään ylläpitäen. Vahvaa (yliavusteista) detonaatiota voidaan ylläpitää pysyvästi vain mekaanisen takatuen avulla (esim. männällä, jonka nopeus $`w_\mathrm{piston} > w_\mathrm{CJ}`$), tai hetkellisesti suoran initiaation, suppenevan geometrian tai Machin varsien törmäysten yhteydessä.

2. **Heikko detonaatio ($`D > D_\mathrm{CJ}`$, $`p_2 < p_\mathrm{CJ}`$, $`M_2 > 1`$):**
   Normaalissa yksivaiheisesti eksotermisessä ZND-aallossa heikkoa detonaatiotilaa $`W`$ ei voida saavuttaa:
   - Johtava inertti iskuaalto heittää virtauksen Rayleighin suoraa pitkin von Neumannin piikkiin aliääniseen tilaan ($`M_\mathrm{vN} < 1`$, $`\eta > 0`$).
   - Eksotermisen reaktion edetessä ($`\lambda: 0 \to 1`$) tila laskeutuu samaa Rayleighin suoraa alaspäin leikaten ensin tasapainohugoniot'n $`\mathcal{H}(\lambda = 1)`$ **vahvassa** pisteessä $`S`$ ($`M_S < 1`$).
   - Matkalla pisteestä $`S`$ heikkoon pisteeseen $`W`$ virtauksen olisi ylitettävä ääninopeus ($`\eta = 0`$) tai jatkettava epäfysikaalisesti arvoihin $`\lambda > 1`$. ZND-yhtälön $`\mathrm{d}u/\mathrm{d}\xi = \dot{\sigma}/\eta`$ mukaan tiukasti positiivisella termisyydellä $`\dot{\sigma} > 0`$ äänirajaa $`\eta = 0`$ ei voi ylittää sileästi.
   - **Poikkeukset:** Heikko detonaatio on fysikaalisesti saavutettavissa ainoastaan (i) **patologisessa (ominaisarvo-)detonaatiossa**, jossa endoterminen reaktiovaihe synnyttää sisäisen satulapisteen ($`\dot{\sigma} = 0, \eta = 0`$) luvun 1.4 mukaisesti, tai (ii) ilman johtavaa iskuaaltoa etenevässä **spontaanissa syttymisaallossa** (Zeldovitšin reaktiivisuusgradienttimekanismi), jossa esilämmitetty tai laserilla sytytetty seos syttyy faasinopeudella $`D_\mathrm{sp} > D_\mathrm{CJ}`$.

### 3.4 Suljetun muodon CJ-detonaationopeus $`D_\mathrm{CJ}`$ polytrooppiselle kaasulle

Polytrooppisessa vakio-$`\gamma`$-kaasussa ääninopeusehto $`u_2^2 = c_2^2 = \gamma p_2 v_2`$ ja massan säilyminen $`u_2 = \dot{m} v_2`$ antavat $`\dot{m}^2 v_2 = \gamma p_2`$. Sijoittamalla tämä liikemäärän säilymisyhtälöön $`p_2 + \dot{m}^2 v_2 = p_1 + \dot{m}^2 v_1`$ (jossa $`\dot{m}^2 v_1 = \gamma p_1 M_\mathrm{CJ}^2`$) saadaan suoraan CJ-tilan paine- ja tilavuussuhteet Mach-luvun $`M_\mathrm{CJ} = D_\mathrm{CJ}/c_1`$ funktioina:

```math
\Pi_\mathrm{CJ} = \frac{p_\mathrm{CJ}}{p_1} = \frac{1 + \gamma M_\mathrm{CJ}^2}{\gamma + 1}, \qquad \mathcal{V}_\mathrm{CJ} = \frac{v_\mathrm{CJ}}{v_1} = \frac{\rho_1}{\rho_\mathrm{CJ}} = \frac{1 + \gamma M_\mathrm{CJ}^2}{(\gamma + 1) M_\mathrm{CJ}^2}.
```

Sijoittamalla $`\Pi_\mathrm{CJ}`$ ja $`\mathcal{V}_\mathrm{CJ}`$ polytrooppiseen Hugoniot'n yhtälöön $`\left(\Pi + \frac{\gamma-1}{\gamma+1}\right)\left(\mathcal{V} - \frac{\gamma-1}{\gamma+1}\right) = \frac{4\gamma}{(\gamma+1)^2} + \frac{2(\gamma-1)}{\gamma+1}\tilde{q}`$ saadaan (algebrallisen sievennyksen jälkeen) eksakti symmetrinen yhtälö:

```math
\left(M_\mathrm{CJ} - \frac{1}{M_\mathrm{CJ}}\right)^2 = \frac{2(\gamma^2 - 1) q}{c_1^2} = \frac{2(\gamma^2 - 1)}{\gamma}\,\tilde{q} \equiv 4K, \qquad K \equiv \frac{(\gamma^2 - 1) q}{2 c_1^2}.
```

Ottamalla neliöjuuri $`M_\mathrm{CJ} - M_\mathrm{CJ}^{-1} = \pm 2\sqrt{K}`$ ja ratkaisemalla positiiviset juuret toisen asteen yhtälöstä $`M_\mathrm{CJ}^2 \mp 2\sqrt{K}\,M_\mathrm{CJ} - 1 = 0`$ saadaan samasta kaavasta **molemmat CJ-nopeudet**:
- **Ylempi CJ-nopeus (detonaatio, $`M_{\mathrm{CJ},+} > 1`$):**

  $`\displaystyle M_{\mathrm{CJ},+} = \sqrt{1 + K} + \sqrt{K}, \qquad D_\mathrm{CJ} = c_1 M_{\mathrm{CJ},+} = \sqrt{c_1^2 + \frac{\gamma^2 - 1}{2}\,q} + \sqrt{\frac{\gamma^2 - 1}{2}\,q}.`$

- **Alempi CJ-nopeus (deflagraatio, $`0 < M_{\mathrm{CJ},-} < 1`$):**

  $`\displaystyle M_{\mathrm{CJ},-} = \sqrt{1 + K} - \sqrt{K} = \frac{1}{M_{\mathrm{CJ},+}}, \qquad D_\mathrm{CJ,def} = c_1 M_{\mathrm{CJ},-} = \sqrt{c_1^2 + \frac{\gamma^2 - 1}{2}\,q} - \sqrt{\frac{\gamma^2 - 1}{2}\,q}.`$

Huomaa tarkka **käänteislukusymmetria** $`M_{\mathrm{CJ},+} M_{\mathrm{CJ},-} = 1 \iff D_\mathrm{CJ} D_\mathrm{CJ,def} = c_1^2`$ sekä laboratoriokoordinaatiston hiukkasnopeuden eksakti, alkulämpötilasta $`c_1`$ riippumaton symmetria:

```math
w_{\mathrm{CJ},\pm} = D_{\mathrm{CJ},\pm}(1 - \mathcal{V}_{\mathrm{CJ},\pm}) = \frac{c_1}{\gamma + 1}\left(M_{\mathrm{CJ},\pm} - \frac{1}{M_{\mathrm{CJ},\pm}}\right) = \pm \sqrt{\frac{2(\gamma - 1)}{\gamma + 1}\,q}.
```

**Lämpötila ja vahvan detonaation raja-arvot ($`K \gg 1`$, eli $`q \gg c_1^2 / (\gamma^2 - 1)`$):**

```math
\frac{T_\mathrm{CJ}}{T_1} = \Pi_\mathrm{CJ}\mathcal{V}_\mathrm{CJ} = \frac{(1 + \gamma M_\mathrm{CJ}^2)^2}{(\gamma + 1)^2 M_\mathrm{CJ}^2},
```

ja vahvan detonaation rajalla ($`M_\mathrm{CJ} \gg 1`$):

```math
D_\mathrm{CJ} \approx \sqrt{2(\gamma^2 - 1) q}, \qquad p_\mathrm{CJ} \approx \frac{\rho_1 D_\mathrm{CJ}^2}{\gamma + 1} = 2(\gamma - 1)\rho_1 q, \qquad \frac{\rho_\mathrm{CJ}}{\rho_1} \approx \frac{\gamma + 1}{\gamma},
```

```math
u_\mathrm{CJ} = c_\mathrm{CJ} \approx \frac{\gamma}{\gamma + 1} D_\mathrm{CJ}, \qquad w_\mathrm{CJ} \approx \frac{1}{\gamma + 1} D_\mathrm{CJ}, \qquad \frac{T_\mathrm{CJ}}{T_1} \approx \frac{2\gamma(\gamma - 1)}{\gamma + 1}\,\tilde{q} = \frac{2\gamma^2}{\gamma + 1}\frac{q}{c_p T_1}.
```

Lisäksi alemmalle CJ-deflagraatiolle $`M_{\mathrm{CJ},-} \to 0`$ rajalla $`\tilde{q} \to \infty`$, mistä seuraa klassinen alaraja deflagraation paineelle:

```math
\frac{p_{\mathrm{CJ},-}}{p_1} = \frac{1 + \gamma M_{\mathrm{CJ},-}^2}{\gamma + 1} > \frac{1}{\gamma + 1} \quad (\text{esim. } > 0{,}417 \text{ kun } \gamma = 1{,}4).
```

---

## 4. Systemaattinen vertailu: detonaatio vs. deflagraatio

### 4.1 $`(v, p)`$-Hugoniot-tason täydellinen kartoitus

Alkutilan $`O = (v_1, p_1)`$ kautta piirretyt pystysuora $`v = v_1`$ ja vaakasuora $`p = p_1`$ jakavat $`(v, p)`$-tason neljään neljännekseen, jotka luokittelevat eksotermisen tasapainohugoniot-käyrän $`\mathcal{H}(q > 0)`$ kaikki haarat yksiselitteisesti:

```text
    p (paine)
    ^
    |  :\   Vahva detonaatio (S): M1 > M_CJ+, M2 < 1 (aliääninen, vaatii tuen)
    |  : \
    |  :  * J+ (Ylempi CJ-detonaatio): M1 = M_CJ+, M2 = 1, s = MINIMI
    |  :   \  Heikko detonaatio (W): M1 > M_CJ+, M2 > 1 (ei ZND-saavutettava,
    |  :    \  paitsi patologinen / faasiaalto)
    |  :     * A (v = v1, isokoorinen räjähdys, D -> oo)
    |  :     |  \
    |  :     |   \  KIELLETTY / EPÄFYSIKAALINEN ALUE (I neljännes):
    |  :     |    \ (p2 - p1)/(v2 - v1) > 0 => m_dot^2 < 0 (imaginaarinen massavirta!)
    |  :     |     \
p1 -+--------+------* B (p = p1, isobaarinen palaminen, D -> 0) ----------------->
    |  :     O(v1,p1) \  Heikko deflagraatio: M1 < M_CJ- < 1, M2 < 1 (kaikki tavalliset liekit)
    |  :     |         * J- (Alempi CJ-deflagraatio): M1 = M_CJ-, M2 = 1, s = MAKSIMI
    |  :     |          \  Vahva deflagraatio: M1 < 1, M2 > 1 (epäfysikaalinen / ei-evolutionaarinen)
    +--:-----+-----------* C (p = 0, v_C = a*v1 + 2*q_tilde*v1) ----------------> v (ominaistilavuus)
       v_min = ((gamma-1)/(gamma+1))*v1
```

1. **II neljännes ($`p_2 > p_1`$, $`v_2 < v_1`$) — Ylempi detonaatiohaara:**
   Täällä $`\frac{p_2 - p_1}{v_1 - v_2} > 0 \implies \dot{m}^2 > 0`$, joten aalto on reaalinen ja yliääninen ($`M_1 \ge M_{\mathrm{CJ},+} > 1`$).
   - *Vahva detonaatio:* $`\mathcal{V}_\mathrm{min} < \mathcal{V}_2 < \mathcal{V}_{\mathrm{CJ},+}`$, $`\Pi_2 > \Pi_{\mathrm{CJ},+}`$, $`M_2 < 1`$.
   - *Ylempi CJ-piste $`J_+`$:* $`\mathcal{V}_2 = \mathcal{V}_{\mathrm{CJ},+}`$, $`\Pi_2 = \Pi_{\mathrm{CJ},+}`$, $`M_2 = 1`$, haaran entropiaminimi.
   - *Heikko detonaatio:* $`\mathcal{V}_{\mathrm{CJ},+} < \mathcal{V}_2 < 1`$, $`\Pi_A < \Pi_2 < \Pi_{\mathrm{CJ},+}`$, $`M_2 > 1`$, päättyen vakiotilavuusräjähdyksen pisteeseen $`A = (v_1, p_A)`$ ($`D \to \infty`$).
2. **I neljännes ($`p_2 > p_1`$, $`v_2 > v_1`$) — Kielletty / epäfysikaalinen alue (kaari $`A \to B`$):**
   Pisteiden $`A = (v_1, p_A)`$ ja $`B = (v_B, p_1)`$ välillä sekä paine että ominaistilavuus kasvavat ($`p_2 - p_1 > 0`$ ja $`v_2 - v_1 > 0`$), joten

   $`\displaystyle \frac{p_2 - p_1}{v_2 - v_1} > 0 \quad \Longrightarrow \quad \dot{m}^2 = \frac{p_2 - p_1}{v_1 - v_2} < 0 \quad \Longrightarrow \quad \dot{m} = \rho_1 D \in i\mathbb{R}.`$

   Massavirta ja aallon nopeus ovat puhtaasti imaginaarisia: mikään stationaarinen 1D-aalto ei voi yhdistää tilaa $`O`$ yhteenkään kaaren $`A\text{--}B`$ tilaan. (Sama $`\dot{m}^2 < 0`$ -kielto koskee III neljännestä $`p_2 < p_1, v_2 < v_1`$, jossa eksotermisen käyrän pisteitä ei muutoinkaan sijaitse.)
3. **IV neljännes ($`p_2 < p_1`$, $`v_2 > v_1`$) — Alempi deflagraatiohaara:**
   Täällä $`p_2 - p_1 < 0`$ ja $`v_1 - v_2 < 0`$, joten $`\dot{m}^2 > 0`$ ja aalto on reaalinen mutta aliääninen ($`0 < M_1 \le M_{\mathrm{CJ},-} < 1`$).
   - *Heikko deflagraatio ($`B \to J_-`$):* $`\mathcal{V}_B < \mathcal{V}_2 < \mathcal{V}_{\mathrm{CJ},-}`$, $`\Pi_{\mathrm{CJ},-} < \Pi_2 < 1`$, $`M_2 < 1`$. Kaikki fysikaaliset laminaariset ja turbulenttiset liekit sijaitsevat tällä haaralla, tyypillisesti lähellä isobaarista pistettä $`B`$ (hyvin pieni painehäviö $`\Delta p / p_1 = -\gamma M_1^2 (\mathcal{V}_2 - 1) \approx -\gamma M_1^2 (\mathcal{V}_B - 1)`$).
   - *Alempi CJ-piste $`J_-`$:* $`\mathcal{V}_2 = \mathcal{V}_{\mathrm{CJ},-}`$, $`\Pi_2 = \Pi_{\mathrm{CJ},-}`$, $`M_2 = 1`$, suurin mahdollinen deflagraationopeus ja deflagraatiohaaran entropiamaksimi.
   - *Vahva deflagraatio ($`J_- \to C`$):* $`\mathcal{V}_{\mathrm{CJ},-} < \mathcal{V}_2 < \mathcal{V}_C`$, $`0 < \Pi_2 < \Pi_{\mathrm{CJ},-}`$, $`M_2 > 1`$. Epäfysikaalinen stationaarisessa 1D-adiabaattisessa virtauksessa: se vaatisi aliäänisestä yliääniseksi siirtymisen vakiopoikkipinnassa pelkällä lämmöntuonnilla (rikkoo ZND-tukkeutumisrajan $`\eta = 0`$). Landau–Lifshitzin evolutionaarisuusehdon mukaan vahvalla deflagraatiolla on 4 ulospäin lähtevää karakteristikkaa (1 ylävirtaan $`u_1 - c_1 < 0`$ ja 3 alavirtaan $`u_2, u_2 \pm c_2 > 0`$) sekä 1 tuntematon rintaman nopeushäiriö $`\delta D`$ — yhteensä 5 tuntematonta vain 3 Rankine–Hugoniot-säilymislakia kohden — joten epäjatkuvuus pysyy alimääräytyneenä ja ei-evolutionaarisena, vaikka liekkinopeuslaki lisäisi 4. ehdon (toisin kuin heikolla deflagraatiolla, jossa 3 lähtevää karakteristikkaa + $`\delta D`$ = 4 tuntematonta vastaavat täsmälleen 3 säilymislakia + 1 liekkinopeuslakia).

#### Verifioitu numeerinen vertailutaulukko vertailukaasulle ($`\gamma = 1{,}4`$, $`\tilde{q} = 20`$)
Vertailuparametrit $`\gamma = 1{,}4`$ ja $`\tilde{q} = 20`$ vastaavat tyypillistä stoikiometristä hiilivety–ilma-seosta ($`c_1 = 347{,}2\;\mathrm{m/s} \implies q = 1{,}722\;\mathrm{MJ/kg}`$, $`D_{\mathrm{CJ},+} = 1882{,}4\;\mathrm{m/s}`$, $`D_{\mathrm{CJ},-} = 64{,}0\;\mathrm{m/s}`$):

| Tila $`(v, p)`$-tasossa | $`\Pi = p/p_1`$ | $`\mathcal{V} = v/v_1`$ | $`\rho/\rho_1`$ | $`T/T_1`$ | $`M_1`$ | $`M_2`$ | $`w_2 / c_1`$ | $`\Delta s / c_v`$ |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| $`O`$ (reagoimaton alkutila) | $`1{,}0000`$ | $`1{,}0000`$ | $`1{,}0000`$ | $`1{,}0000`$ | — | — | $`0{,}0000`$ | $`0{,}0000`$ |
| $`\mathrm{vN}`$ (CJ:n inertti isku, $`q=0`$) | $`34{,}1270`$ | $`0{,}1950`$ | $`5{,}1278`$ | $`6{,}6553`$ | $`5{,}4217`$ | $`0{,}4098`$ | $`+4{,}3644`$ | $`1{,}2415`$ |
| $`S_\mathrm{det}`$ (vahva, $`1{,}2\,D_\mathrm{CJ}`$) | $`38{,}7513`$ | $`0{,}3629`$ | $`2{,}7552`$ | $`14{,}0647`$ | $`6{,}5060`$ | $`0{,}6296`$ | $`+4{,}1447`$ | $`2{,}2383`$ |
| **$`J_+`$ (CJ-detonaatio)** | **$`17{,}5635`$** | **$`0{,}5975`$** | **$`1{,}6736`$** | **$`10{,}4943`$** | **$`5{,}4217`$** | **$`1{,}0000`$** | **$`+2{,}1822`$** | **$`2{,}1448`$** |
| $`W_\mathrm{det}`$ (heikko, $`1{,}2\,D_\mathrm{CJ}`$) | $`11{,}4649`$ | $`0{,}8234`$ | $`1{,}2145`$ | $`9{,}4402`$ | $`6{,}5060`$ | $`1{,}7436`$ | $`+1{,}1489`$ | $`2{,}1673`$ |
| $`A`$ (isokoorinen, $`\mathcal{V}=1`$) | $`9{,}0000`$ | $`1{,}0000`$ | $`1{,}0000`$ | $`9{,}0000`$ | $`\infty`$ | $`\infty`$ | $`0{,}0000`$ | $`2{,}1972`$ |
| $`B`$ (isobaarinen, $`\Pi=1`$) | $`1{,}0000`$ | $`6{,}7143`$ | $`0{,}1489`$ | $`6{,}7143`$ | $`0`$ | $`0`$ | $`0{,}0000`$ | $`2{,}6659`$ |
| $`W_\mathrm{def}`$ (heikko liekki, $`M_1=0{,}01`$) | $`0{,}9992`$ | $`6{,}7188`$ | $`0{,}1488`$ | $`6{,}7134`$ | $`0{,}0100`$ | $`0{,}0259`$ | $`-0{,}0572`$ | $`2{,}6661`$ |
| **$`J_-`$ (CJ-deflagraatio)** | **$`0{,}4365`$** | **$`12{,}8311`$** | **$`0{,}0779`$** | **$`5{,}6009`$** | **$`0{,}1844`$** | **$`1{,}0000`$** | **$`-2{,}1822`$** | **$`2{,}7437`$** |
| $`C`$ (nollapaineraja, $`\Pi=0`$) | $`0{,}0000`$ | $`46{,}0000`$ | $`0{,}0217`$ | $`0{,}0000`$ | $`0{,}1260`$ | $`\infty`$ | $`-5{,}6695`$ | $`-\infty`$ |

Taulukosta näkyvät suoraan kaikki teoreettiset tulokset: $`p_\mathrm{vN}/p_\mathrm{CJ} = 1{,}9431`$ ja eksakti ylipaineen kaksinkertaistuminen $`(34{,}1270 - 1) = 2(17{,}5635 - 1)`$, eksakti hiukkasnopeuksien symmetria $`w_{J_+}/c_1 = +2{,}1822 = -w_{J_-}/c_1`$ sekä $`w_\mathrm{vN} = 2 w_{J_+}`$, ja erityisesti **entropian tiukka järjestys**:

```math
\Delta s_{\mathrm{CJ},+} \;<\; \Delta s_A \;<\; \Delta s_B \;<\; \Delta s_{\mathrm{CJ},-}.
```

Tämä universaali epäyhtälö (pätevä kaikille $`\gamma > 1, \tilde{q} > 0`$, sillä $`J_+`$ on detonaatiohaaran globaali entropiaminimi sisältäen pisteen $`A`$, Bernoullin epäyhtälöstä $`(1 + \frac{\gamma-1}{\gamma}\tilde{q})^\gamma > 1 + (\gamma - 1)\tilde{q} \implies \Delta s_A < \Delta s_B`$, ja $`J_-`$ on deflagraatiohaaran maksimi) selittää perustavanlaatuisen termodynaamisen syyn siihen, miksi **detonaatiopohjainen paineenkasvupalaminen** (esim. pyörivä detonaatiomoottori RDE ja Fickett–Jacobs-kiertoprosessi) tuottaa **vähemmän entropiaa** — ja mahdollistaa siten suuremman teoreettisen termisen hyötysuhteen — kuin vakiotilavuus- (Humphrey) tai vakiopainepalaminen (Brayton/deflagraatio): adiabaattinen iskupuristus nostaa lämpötilan korkeaksi ($`T_\mathrm{vN}`$) ennen lämmönvapautumista, jolloin kemiallinen lämpö $`q`$ vapautuu korkeammassa keskilämpötilassa pienentäen termiä $`\int \delta q / T`$.

### 4.2 Kvantitatiivinen ja fysikaalinen vertailutaulukko

| Ominaisuus | Detonaatio (CJ, kaasuseokset STP) | Deflagraatio (heikko liekki, kaasuseokset STP) |
| :--- | :--- | :--- |
| **Etenemisnopeus ($`M_1 = D/c_1`$)** | **Yliääninen:** $`M_1 \sim 5\text{--}10`$ ($`D \sim 1500\text{--}3000\;\mathrm{m/s}`$; tiiviissä räjähteissä $`7\text{--}9\;\mathrm{km/s}`$) | **Aliääninen:** $`M_1 \sim 10^{-3}\text{--}10^{-1}`$ (laminaarinen $`S_L \sim 0{,}3\text{--}3\;\mathrm{m/s}`$, turbulenttinen $`S_T \sim 10\text{--}100\;\mathrm{m/s}`$) |
| **Lopputilan Mach-luku ($`M_2`$)** | $`M_2 = 1`$ (CJ) tai $`M_2 < 1`$ (vahva) | $`M_2 < 1`$ (tyypillisesti $`M_2 \ll 1`$; enintään $`M_2 = 1`$ CJ-deflagraatiossa) |
| **Painesuhde ($`p_2 / p_1`$)** | Voimakas **puristus:** $`p_\mathrm{CJ}/p_1 \sim 15\text{--}40`$ ($`p_\mathrm{vN}/p_1 \sim 30\text{--}80`$) | Lievä **paineenlasku:** $`p_2/p_1 \lesssim 1`$ ($`\approx 0{,}98\text{--}1{,}00`$; teoreettinen alaraja $`\frac{1}{\gamma+1} \approx 0{,}42`$ CJ-deflagraatiossa) |
| **Tiheyssuhde ($`\rho_2 / \rho_1`$)** | **Puristus:** $`\rho_\mathrm{CJ}/\rho_1 \approx \frac{\gamma+1}{\gamma} \sim 1{,}7\text{--}1{,}8`$ ($`\rho_\mathrm{vN}/\rho_1 \sim 4\text{--}6`$) | **Laajeneminen:** $`\rho_2/\rho_1 \approx T_1 / T_2 \sim 0{,}1\text{--}0{,}2`$ ($`5\text{--}10`$-kertainen tilavuuden kasvu) |
| **Lämpötilasuhde ($`T_2 / T_1`$)** | Erittäin korkea: $`T_\mathrm{CJ}/T_1 \sim 8\text{--}13`$ (iskupuristuksen $`p\,\mathrm{d}v`$-työ lisää lämpöä) | Korkea: $`T_2/T_1 \sim 6\text{--}9`$ (lähellä adiabaattista isobaarista liekkilämpötilaa $`T_1 + q/c_p`$) |
| **Aaltokoordinaatiston nopeus ($`u_2 / u_1`$)** | Hidastuu ($`u_2 < u_1`$, sillä $`\rho_2 > \rho_1`$) | Kiihtyy ($`u_2 > u_1`$, sillä $`\rho_2 < \rho_1`$) |
| **Laboratorion hiukkasnopeus ($`w_2`$)** | **Sama suunta** kuin aaltorintamalla ($`w_\mathrm{CJ} \approx \frac{D_\mathrm{CJ}}{\gamma+1} > 0`$) | **Vastakkainen suunta** liekkirintamaan nähden ($`w_2 < 0`$, tuotteet laajenevat taaksepäin) |
| **Etenemismekanismi** | **Adiabaattinen iskupuristus ja itsesyttymis-autoignition** (hydrodynaaminen Euler-kytkentä) | **Molekyylitason lämmönjohtuminen ja ainediffuusio** (diffusiivis-reaktiivinen kytkentä) |
| **Nopeuden määräytyminen** | **Termodynaamisesti kiinnitetty:** $`D_\mathrm{CJ}(q, \gamma, c_1)`$ riippumaton kuljetuskertoimista | **Kineettis-diffusiivinen ominaisarvo:** $`S_L \sim \sqrt{\alpha_\mathrm{th}/\tau_\mathrm{rxn}}`$ riippuu suoraan $`\kappa`$:sta, $`\mathcal{D}`$:stä ja kinetiikasta |
| **Entropian muutos ($`\Delta s`$)** | $`\Delta s_{\mathrm{CJ},+} > 0`$, **minimi** detonaatiohaaralla; pienempi kuin deflagraatiossa ($`\Delta s_{\mathrm{CJ},+} < \Delta s_A < \Delta s_B < \Delta s_{\mathrm{CJ},-}`$) | $`\Delta s > 0`$, suurempi entropiantuotto kuin CJ-detonaatiossa; **maksimi** pisteessä $`J_-`$ |

### 4.3 Deflagraatio–detonaatio-siirtymä (DDT)

Deflagraatio voi sopivissa olosuhteissa (erityisesti suljetuissa kanavissa, esteiden läsnäollessa tai suurissa astrofysikaalisissa ympäristöissä) kiihtyä spontaanisti detonaatioksi. Tätä epälineaarista ja moniskaalaista siirtymää kutsutaan **deflagraatio–detonaatio-siirtymäksi** (*Deflagration-to-Detonation Transition*, DDT), ja se etenee neljässä päävaiheessa:

1. **Liekin kiihtyminen (*flame acceleration*):** Suljetun kanavan päässä sytytetyn deflagraation tuottama voimakas terminen laajeneminen ($`\rho_1/\rho_2 \sim 5\text{--}8`$) toimii männän tavoin työntäen palamatonta kaasua liekin edelle. Syntyvä virtaus luo rajakerroksia, esteiden aiheuttamaa pyörteisyyttä ja hydrodynaamisia epästabiilisuuksia (**Darrieus–Landau**-, **Rayleigh–Taylor**- sekä isku-liekki-vuorovaikutuksessa **Richtmyer–Meshkov**-epästabiilisuus). Liekkirintaman pinta-ala kasvaa räjähdysmäisesti, mikä kasvattaa tilavuuspolttonopeutta ja kiihdyttää edellä kulkevaa virtausta entisestään (**Šelkinin / Shelkinin positiivinen takaisinkytkentä**).
2. **Johtavan iskuaallon muodostuminen ja esilämmitys:** Kiihtyvän turbulenttisen liekin eteen säteilemät puristusaallot kuroutuvat yhteen jyrkäksi johtavaksi iskuaalloksi, joka puristaa ja esilämmittää iskun ja liekkiharjan välisen palamattoman seoksen. Turbulenttinen liekki saavuttaa ns. tukkeutuneen nopean deflagraation tilan (lähellä palamistuotteiden ääninopeutta).
3. **Paikallinen räjähdys ja Zeldovitšin reaktiivisuusgradienttimekanismi (SWACER):** Iskun ja liekin välisessä esilämmitetyssä, epähomogeenisessa vyöhykkeessä (tai rajakerroksessa / esteen kulmassa) muodostuu kuumia pisteitä (*hot spots*), joissa itsesyttymisajan spatiaalinen gradientti $`\nabla \tau_\mathrm{ind}`$ määrittää spontaanin syttymisaallon faasinopeuden:

   $`\displaystyle D_\mathrm{sp} = \left|\nabla \tau_\mathrm{ind}\right|^{-1}.`$

   Kun spontaani syttymisaalto etenee lähellä paikallista äänennopeutta ($`D_\mathrm{sp} \approx c`$), vapautuva kemiallinen energia kytkeytyy koherentisti etenevään paineaaltoon (**SWACER** — *Shock Wave Amplification by Coherent Energy Release*, Lee ym. 1978), vahvistaen painepulssin äkillisesti voimakkaaksi iskuaalloksi.
4. **Yliavusteisen detonaation synty, retonaatio ja relaksaatio CJ-tilaan:** Koherentin vahvistumisen huipulla syntyy paikallinen räjähdys (*explosion in the explosion*), joka lähettää eteenpäin aluksi **yliavusteisen (vahvan) detonaation** ($`D > D_\mathrm{CJ}`$) ja taaksepäin palamistuotteisiin etenevän **retonaatioiskuaallon** (*retonation wave*). Takaa saapuvat harvennusaallot hidastavat etenevän yliavusteisen rintaman nopeasti kohti itsekantavaa, kolmiulotteista solurakenteista **Chapman–Jouguet-detonaatiota**.

---

## 5. Yhteenveto matemaattisesta verifioinnista

Kaikki tämän luvun johdot ja numeeriset tulokset on tarkistettu itsenäisellä Python/NumPy-verifiointiskriptillä `C:\Users\aleee\.gemini\antigravity\brain\5e2b02bf-f87b-4263-a241-73da4edddfb3\scratch\verify_theory.py` (parametrisarjoilla $`\gamma \in \{1{,}15; 1{,}3; 1{,}4; 5/3\}`$ ja $`\tilde{q} \in \{0{,}5; 5; 20; 100\}`$):
- **Rankine–Hugoniot ja polytrooppinen kaasu:** Entalpia- ja sisäenergiamuotojen yhtäpitävyys, suorakulmainen hyperbeli, asymptootit, ankkuripisteet $`A, B, C`$ sekä kaksi-$`\gamma`$-raja-arvot ($`D_\mathrm{CJ}^2 \to 2(\gamma_2^2 - 1)q`$ ja $`p_\mathrm{vN}/p_\mathrm{CJ} \to 2(\gamma_2 + 1)/(\gamma_1 + 1)`$) varmennettu koneelliseen tarkkuuteen ($`\le 10^{-10}`$).
- **CJ-lauseet ja entropia:** Eksakti sivuamiskulmakerroin, ääninopeusehto $`M_2 = 1`$, käänteislukusymmetria $`M_{\mathrm{CJ},+} M_{\mathrm{CJ},-} = 1`$, yleinen entropia–Mach-identiteetti (3.3) kaikilla neljällä osahaaralla, eksakti toisen derivaatan lause (3.4) (sekä analyyttisesti tarkkuudella $`10^{-11}`$ että keskusdifferenssillä), ylipaineen kaksinkertaistuminen $`p_\mathrm{vN} - p_1 = 2(p_\mathrm{CJ} - p_1)`$, hiukkasnopeussymmetria $`w_{\mathrm{CJ},\pm} = \pm\sqrt{\frac{2(\gamma-1)}{\gamma+1}q}`$ sekä entropian tiukka järjestys $`\Delta s_{\mathrm{CJ},+} < \Delta s_A < \Delta s_B < \Delta s_{\mathrm{CJ},-}`$ varmennettu.
- **ZND-differentiaaliyhtälöt ja patologinen satulapiste:** Monikomponenttisen muuttuvamoolimassaisen termisyyden yhtäpitävyys relaation $`\rho(\partial v/\partial \lambda)_{p,h}`$ kanssa varmennettu; 1D-Arrhenius-ZND-yhtälöiden RK4-integrointi säilytti massan, liikemäärän ja kokonaisentalpian $`< 1{,}4 \times 10^{-14}`$ virheellä ja toisti Rayleighin lämpötilamaksimin $`T_\mathrm{max}/T_\mathrm{CJ} = 1{,}028571`$ kohdassa $`M = 1/\sqrt{\gamma} = 0{,}84515`$; kaksivaiheisen eksotermis–endotermisen patologisen mallin sileä ylitys satulapisteen ($`\dot{\sigma} = 0, \eta = 0`$) yli heikolle yliääniselle haaralle ($`M_2 = 1{,}3261 > 1`$) varmennettu.
