# Ennenkuulumaton teoreettinen synteesi ja matemaattinen havainto: ZND-detonaation akustisen horisontin ekstremaalisuus, kriittinen reaktiokertaluku $`\nu_c = 1/2`$ ja spontaani ekstremaalisuuden rikkoutuminen

> **Episteeminen tarkkuuslauseke:** Tässä luvussa erotellaan tiukasti (i) *eksplisiittisesti todistetut matemaattiset lauseet* 1D- ja kvasi-1D-kitkattoman reaktiivisen Euler–ZND-teorian sisällä, (ii) *uusi tieteidenvälinen teoreettinen synteesi*, joka yhdistää ZND-detonaatiostabiliteetin, kaarevien rintamien dynamiikan (DSD), patologiset detonaatiot ja analogisen gravitaation horisonttigeometrian, sekä (iii) *falsifioitavat fysikaaliset hypoteesit ja ennusteet*, joiden toteutuminen 3D-solurakenteisissa tai dissipatiivisissa virroissa vaatii suoraa numeerista tai kokeellista testausta. Kaikki tässä esitetyt yhtälöt, skaalauslait, moni-tilanyhtälötarkistukset ja $`4\times 4`$- / $`5\times 5`$-linearisoitujen Euler-operaattoreiden spektrit on verifioitu itsenäisellä Python/NumPy-ohjelmalla `verify_novel_observation.py`.

---

## 1. Kandidaattihavaintojen systemaattinen karsinta

Ennen lopullisen havainnon valintaa muodostettiin ja testattiin matemaattisesti neljä täsmälliseen ZND-, Rankine–Hugoniot- (RH) ja Chapman–Jouguet- (CJ) teoriaan pohjautuvaa kandidaattia:

| Kandidaatti | Matemaattinen ydin | Miksi säilytettiin / karsittiin |
| :--- | :--- | :--- |
| **K1 (Valittu): ZND-detonaation akustisen horisontin ekstremaalisuus, $`\nu_c = 1/2`$ kausaalieristyksen faasitransitio ja spontaani ekstremaalisuuden rikkoutuminen** | Yleisen tilanyhtälön ($`\mathcal{G} > 0`$) akustinen pintagravitaatio $`\kappa_H`$, kriittinen kertaluku $`\nu_c = 1/2`$, $`4\times 4`$/$`5\times 5`$-Frobenius-spektri $`r_{\text{Frob}}(s) = -1 - (s-\mu+\frac{1}{2}b_*)/\kappa_*`$, yleinen raja $`\kappa_* > \mu_{\text{chem}}`$ ($`b_*=0`$: $`s_{L^\infty}<0`$) ja $`L^2`$-säännöllisyysylitys. | **Valittu.** Pätee mielivaltaiselle tilanyhtälölle (ideaalikaasu, Noble–Abel-räjähde, kaasu+säteily-plasma); yhdistää yhtenäiseksi akustisen pintagravitaation teoriaksi aiemmin erilliset ilmiöt (Sharpe 1999b:n patologisten, Watt & Sharpe 2004:n kaarevien ja Short ym. 2008:n $`\nu=1/2`$-detonaatioiden säännölliset Frobenius-spektrit sekä Liberati–Sonego–Visser 2000:n divergoiva pintagravitaatio) ja tuottaa suoria falsifioitavia ennusteita astrofysiikassa, tiiviin aineen räjähteissä ja RDE-propulsiossa. |
| **K2 (Karsittu): Reaktiovyöhykkeen universaali entropiakatto** | Ideaalikaasun vahvassa CJ-rajassa ($`Q \to \infty`$) reaktiovyöhykkeen entropiankasvu saturoituu vakioon $`\Delta s_{\text{rxn}}/c_v \to \ln[\frac{1}{2}(\frac{\gamma}{\gamma-1})^\gamma] > 1 - \ln 2`$, kun taas shokkientropia kasvaa rajatta ($`\sim \ln Q`$). | Vaikka numeerisesti eksakti (tarkistettu alustavissa kokeissa), tulos on suora 3-rivinen seuraus vakio-$`\gamma`$-ideaalikaasun vahvan shokin RH-algebrasta ($`p_{\text{vN}}/p_{\text{CJ}}\to 2`$) ja menettää yksinkertaisen vakiorajansa reaalikaasuissa (ionisaatio, säteilypaine $`c_v \neq \text{vakio}`$). |
| **K3 (Karsittu): Patologisen detonaation metastabiilin saannon ja kausaalisen vipuvaikutuksen vaihtokauppa** | Kaksivaiheisessa reaktiossa $`A\to B\to C`$ äänitason siirtyminen sisäosaan leikkaa kausaalikytkennän ja jäädyttää metastabiilin välituotteen $`B`$ Taylor-aaltoon. | Olennaisin osa on jo laadullisesti tunnettu (Fickett & Davis 1979; Sharpe 1999a; Shaw & Johnson 1987); määrällinen optimi riippuu vahvasti reaktiomallin yksityiskohdista eikä tuota yhtä universaalia EOS-riippumatonta invarianttia kuin K1. |
| **K4 (Karsittu): Relativistisen ja epärelativistisen CJ-taitteen katastrofiteoreettinen dualiteetti** | Rayleigh-suoran ja Hugoniot-käyrän sivuamispisteen muotoilu $`A_2`$-taitekatastrofina. | Kvantitatiivinen ydin ($`c-u \propto \sqrt{1-\lambda}`$ neliöjuuritaite) sisältyy jo eksaktina Lauseena 1 osaksi K1:tä, joka vie sen paljon pidemmälle PDE-spektriteoriaan. |

---

## 2. Havainnon ydin tiivistetysti

Klassisessa detonaatioteoriassa Chapman–Jouguet- (CJ) äänitaso ($`M = 1`$, $`u = c`$ aallon koordinaatistossa) tunnetaan yksisuuntaisena *akustisena tapahtumahorisonttina*, joka eristää johtavan shokin ja reaktiovyöhykkeen takana seuraavasta Taylorin harvennusaallosta (Fickett & Davis 1979; Kasimov & Stewart 2004). Analogisen gravitaation kielessä (Unruh 1981; Visser 1998) tällaiselle stationaariselle äänikurkkupinnalle määritellään **akustinen pintagravitaatio** (ylävirtaan kulkevien $`C_-`$-akustisten karakteristikkojen eksponentiaalinen irtautumisnopeus eli Lyapunov-eksponentti):

```math
\kappa_H \equiv \left.\frac{d(u - c)}{dx}\right|_{u = c} = -\left.\frac{d v_-}{dx}\right|_{x = x_H}, \qquad v_-(x) \equiv c(x) - u(x) \ge 0,
```

jossa $`x \ge 0`$ on etäisyys johtavan shokin ($`x = 0`$) takana virtaussuuntaan kohti äänitasoa $`x = x_H`$.

Tässä työssä osoitetaan eksaktisti neljä toisiinsa kytkeytyvää tulosta:

1. **Jokainen tavallinen täydellisen reaktion ZND-detonaatio on ekstremaalinen akustinen horisontti ($`\kappa_{\text{CJ}} = 0`$):** Rankine–Hugoniot-käyrän ja Rayleigh-suoran neliöllinen sivuaminen CJ-pisteessä pakottaa mille tahansa säännölliselle tilanyhtälölle (jossa Thompsonin perusderivaatta $`\mathcal{G}_{\text{CJ}} > 0`$) universaalin lain $`c(\lambda)-u(\lambda) = c_{\text{CJ}}\sqrt{\mathcal{G}_{\text{CJ}}\sigma_{\text{CJ}}(1-\lambda)} + O(1-\lambda)`$. Tästä seuraa täsmällinen **kriittinen reaktiokertaluku $`\nu_c = 1/2`$** reaktionopeuslaille $`r(\lambda) \sim k_{\text{CJ}}(1-\lambda)^\nu`$:
   - Kun $`\nu > 1/2`$ (kaasufaasin Arrhenius $`\nu = 1`$, astrofysiikan bimolekulaarinen $`^{12}\text{C}+{}^{12}\text{C}`$-palaminen $`\nu = 2`$ sekä tiiviin aineen kutistuvan pallon raepalaminen $`\nu = 2/3`$), akustinen pintagravitaatio häviää identtisesti ($`\kappa_{\text{CJ}} = 0`$). Erityisesti ikkunassa $`1/2 < \nu < 1`$ (kuten $`\nu = 2/3`$) **reaktiovyöhykkeen spatiaalinen paksuus $`x_{\text{CJ}}`$ on äärellinen, mutta horisontti on silti ekstremaalinen ($`\kappa_{\text{CJ}} = 0`$) ja akustinen paluuaika $`\tau_{\text{ac}} = \infty`$!**
   - Kun $`\nu = 1/2`$ (kriittinen neliöjuurikinetiikka, Short ym. 2008), pintagravitaatio on äärellinen ja positiivinen: $`\kappa_{\text{CJ}} = \frac{1}{2}\sqrt{\mathcal{G}_{\text{CJ}}\sigma_{\text{CJ}}}\,k_{\text{CJ}} > 0`$.
   - Kun $`\nu < 1/2`$ (mukaan lukien klassinen $`\nu = 0`$ askelfunktio-/neliöaaltomalli), pintagravitaatio divergoi ($`\kappa_{\text{CJ}} = +\infty`$, reaktiivinen toteutuma Liberati, Sonego & Visser 2000 -ilmiöstä), $`C_-`$-karakteristikkayhtälö menettää Lipschitz-yksikäsitteisyyden (Peanon epäyksikäsitteisyys) ja **akustinen paluuaika äänitasolta shokille on äärellinen ($`\tau_{\text{ac}} < \infty`$), mikä rikkoo CJ-tason yksisuuntaisen kausaalieristyksen!**
2. **Spontaani ekstremaalisuuden rikkoutuminen ($`\kappa: 0 \to \kappa_* > 0`$) ja yleinen kaarevuuslaki $`K^{1 - 1/(2\nu)}`$:** Heti kun ekstremaaliseen ($`\nu > 1/2`$) detonaatioon lisätään joko (a) **endoterminen / negatiivisen termisyyden sivureaktio** (patologinen ominaisarvodetonaatio, esim. tyypin Ia supernovan fotodisintegraatio tai kondensoituminen) tai (b) mielivaltaisen pieni **rintaman geometrinen kaarevuus $`K > 0`$** (Detonation Shock Dynamics, DSD), äänitaso siirtyy sisäiseen yleistettyyn CJ-satulapisteeseen ja ekstremaalisuus rikkoutuu spontaanisti. Kaarevalle rintamalle osoitetaan yleinen epäanalyyttinen skaalauslaki $`\kappa_*(K) \propto K^{1 - 1/(2\nu)}`$ (esim. $`K^{1/4}`$ tiiviille raeräjähteelle $`\nu = 2/3`$, $`K^{1/2}`$ kaasun Arrheniukselle $`\nu = 1`$ ja $`K^{3/4}`$ hiilifuusiolle $`\nu = 2`$).
3. **Fuchs–epäsäännöllinen spektrisiirtymä ja yhtenäinen selitys vaimeneville diskreeteille moodeille:** Täyden $`4\times 4`$- ja $`5\times 5`$-linearisoidun reaktiivisen Euler-järjestelmän analyysi osoittaa, että ekstremaalisella CJ-horisontilla ($`\kappa = 0`$) äänipiste on normaali-moodiyhtälön **epäsäännöllinen (oleellinen) erikoispiste**, jolloin koko vasen puolitaso $`\mathrm{Re}(s) < 0`$ romahtaa oleelliseen spektriin ilman diskreettejä vaimenevia moodeja. Kun ekstremaalisuus rikkoutuu ($`\kappa_* > 0`$ joko $`\nu = 1/2`$-, patologisessa tai kaarevassa detonaatiossa), äänipiste muuttuu **Fuchsin säännölliseksi erikoispisteeksi**, jonka eksakti akustinen Frobenius-eksponentti (koostumuksesta riippumattomalle jäätyneelle äänennopeudelle $`b_* = 0`$; yleinen $`b_* \neq 0`$ -siirtymä yhtälössä 13b) on

   $`\displaystyle r_{\text{Frob}}(s) = -1 - \frac{s - \mu_{\text{chem}}}{\kappa_*}, \qquad \mu_{\text{chem}} = \frac{\gamma - 1}{2}\dot{\sigma}_{1,*}\frac{E_1 - E_2}{T_*}.`$

   Tämä avaa vasempaan puolitasoon äärellisen **spektriraon**, jonka rajat ovat $`s_{L^2} = \mu_{\text{chem}} - \frac{1}{2}\kappa_*`$ (äärellinen akustinen energia) ja $`s_{L^\infty} = \mu_{\text{chem}} - \kappa_*`$ (rajoitettu amplitudi) — yhdistäen yhteen suljetun muodon pintagravitaatiokehykseen G. J. Sharpen (1999b, *JFM* 401, 311–338), Watt & Sharpen (2004) sekä Short ym. (2008) aiemmin erikseen suorittamat paikalliset Frobenius-analyysit eristetyille stabiileille (vaimeneville) moodeille.
4. **Eksakti termoakustinen horisonttiraja ($`\kappa_* > \mu_{\text{chem}}`$ aina), $`b_* \neq 0`$ -siirtymä ja $`L^2`$-säännöllisyysylitys:** Patologisen satulapisteen toisen asteen ominaisarvoyhtälöstä $`\kappa_*^2 - \mu_{\text{chem}}\kappa_* - \frac{1}{2}\mathcal{G}_*\alpha_{\text{chem}} = 0`$ seuraa algebrallisesti identiteetti $`\kappa_* > \mu_{\text{chem}}`$ **kaikilla fysikaalisesti toteutuvilla parametreilla**, joten kun $`b_* = 0`$, $`L^\infty`$-raja $`s_{L^\infty} = \mu_{\text{chem}} - \kappa_*`$ pysyy aina tiukasti negatiivisena (koostumuksesta riippuvan äänennopeuden tapauksessa $`b_* \neq 0`$ raja siirtyy muotoon $`s_{L^\infty} = \mu_{\text{chem}} - (\kappa_* + \frac{1}{2}b_*)`$ ja voi ylittää nollan aidossa satulassa, kun $`b_* < 0`$ ja $`|b_*|\mu_{\text{chem}} > \mathcal{G}_*\alpha_{\text{chem}}`$). Jo tapauksessa $`b_* = 0`$, kun eksoterminen aktivointienergia ylittää endotermisen ($`E_1 > E_2`$, eli paikallinen Rayleigh-vahvistus äänitasolla $`\mu_{\text{chem}} > 0`$) yli tarkan kynnyksen $`\mu_{\text{chem}} > \frac{1}{2}\sqrt{\mathcal{G}_*\alpha_{\text{chem}}}`$, **$`L^2`$-säännöllisyysraja $`s_{L^2}`$ ylittää imaginaariakselin ($`r_{\text{Frob}}(0) > -1/2`$)**. Tämä muodostaa tarkan matemaattisen potenssilaki-$`L^2`$-integroituvuusanalogian lähes ekstremaalisten mustien aukkojen vahvan kosmisen sensuurin (Strong Cosmic Censorship) kynnykselle $`\beta = |\mathrm{Im}\,\omega|/\kappa_- > 1/2`$ (Cardoso ym. 2018, *PRL* 120, 031103), jossa $`\beta > 1/2`$ määrää vaimenevan skalaarihäiriön $`H^1_{\text{loc}}`$-säännöllisyyden ($`\partial_u\phi \sim u^{\beta-1} \in L^2`$) Cauchy-horisontilla, kun taas tässä $`r_{\text{Frob}}(0) > -1/2`$ määrää akustisen painehäiriön $`\psi_- \sim \xi^{r_{\text{Frob}}}`$ $`L^2`$-integroituvuuden äänitasolla (eri PDE, sama horisontin eksponenttikynnys).

---

## 3. Matemaattiset todistukset (yleinen tilanyhtälö ja $`4\times 4`$ / $`5\times 5`$ Euler-järjestelmä)

### 3.1 Lause 1: Yleisen tilanyhtälön neliöjuurilaki CJ-tason läheisyydessä

Tarkastellaan stationaarista yksiulotteista ZND-detonaatiota shokkiin sidotussa koordinaatistossa mielivaltaisella säännöllisellä tilanyhtälöllä $`e = e(p, v, \lambda)`$, missä $`v = 1/\rho`$ on ominaisvolume, $`p`$ paine, $`s`$ ominaisentropia, $`c = \sqrt{-v^2(\partial p/\partial v)_{s,\lambda}}`$ jäätynyt äänennopeus ja $`\lambda \in [0, 1]`$ reaktion etenemisaste. Määritellään Thompsonin (1971) kaasudynamiikan perusderivaatta (isentropin kuperuusmitta) ja dimensioton termisyyskerroin:

```math
\mathcal{G} \equiv \frac{v^3}{2 c^2}\left(\frac{\partial^2 p}{\partial v^2}\right)_{s,\lambda} = 1 - \frac{v}{c}\left(\frac{\partial c}{\partial v}\right)_{s,\lambda} = 1 + \frac{\rho}{c}\left(\frac{\partial c}{\partial \rho}\right)_{s,\lambda}, \qquad \sigma \equiv \frac{v}{c^2}\left(\frac{\partial p}{\partial \lambda}\right)_{e,v}.
```

Ideaalikaasulle $`\mathcal{G} = \frac{\gamma + 1}{2}`$, Noble–Abel-kovolyymitilanyhtälölle $`p(v - b) = RT`$ pätee tilasta riippuva $`\mathcal{G}(v) = \frac{\gamma + 1}{2}\frac{v}{v - b}`$, ja astrofysiikan kaasu + mustan kappaleen säteily -plasmalle $`\mathcal{G}`$ vaihtelee sileästi säteilypaineosuuden $`1 - \beta_r`$ mukaan.

**Todistus.** Stationaarisessa 1D-ZND-virtauksessa massan ja liikemäärän säilyminen pakottavat tilan Rayleigh-suoralle $`u = m v`$, $`p(v) = p_1 + m^2(v_1 - v)`$, missä $`m = \rho_1 D`$. Eksakti yleisen tilanyhtälön ZND-differentiaaliyhtälö (Fickett & Davis 1979) on

```math
\frac{dv}{dx} = \frac{v}{u}\frac{\dot{\sigma}}{\eta}, \qquad \frac{d\lambda}{dx} = \frac{r}{u}, \qquad \eta \equiv 1 - M^2 = 1 - \frac{m^2 v^2}{c^2}, \qquad \dot{\sigma} = \sigma r.
```

Oletetaan aluksi jäätyneen äänennopeuden olevan eksplisiittisesti riippumaton $`\lambda`$:sta vakiossa $`(p, v)`$ eli $`(\partial c/\partial \lambda)_{p,v} = 0`$ (pätee eksaktisti vakio-$`\gamma`$-ideaalikaasulle, Noble–Abel-tilanyhtälölle ja kaasu+säteily-plasmalle; yleinen tapaus $`b_* \neq 0`$ annetaan huomautuksessa alla). Differentioimalla $`\eta(v) = 1 - m^2 v^2 / c^2(p(v), v)`$ pitkin Rayleigh-suoraa saadaan

```math
\left.\frac{\partial \eta}{\partial v}\right|_{\text{Rayleigh}} = -M^2\left(\frac{2}{v} - \frac{2}{c}\left.\frac{\partial c}{\partial v}\right|_{\text{Rayleigh}}\right).
```

Juuri Chapman–Jouguet-pisteessä ($`M = 1`$, $`\lambda = 1`$) Rayleigh-suoran kulmakerroin on $`\frac{dp}{dv} = -m^2 = -\frac{c^2}{v^2} = \left(\frac{\partial p}{\partial v}\right)_s`$, joten Rayleigh-suora **sivuaa isentroppia** $`s = s_{\text{CJ}}`$! Siksi $`\left.\frac{\partial c}{\partial v}\right|_{\text{Rayleigh, CJ}} = \left(\frac{\partial c}{\partial v}\right)_{s,\text{CJ}} = \frac{c_{\text{CJ}}}{v_{\text{CJ}}}(1 - \mathcal{G}_{\text{CJ}})`$, josta seuraa yleinen identiteetti

```math
\left.\frac{\partial \eta}{\partial v}\right|_{\text{Rayleigh, CJ}} = -\left[\frac{2}{v_{\text{CJ}}} - \frac{2}{v_{\text{CJ}}}(1 - \mathcal{G}_{\text{CJ}})\right] = -\frac{2\mathcal{G}_{\text{CJ}}}{v_{\text{CJ}}}. \qquad \text{(1)}
```

Yhdistämällä (1) ZND-yhtälöön $`\frac{dv}{d\lambda} = \frac{v\sigma}{\eta}`$ saadaan CJ-pisteen ympäristössä ($`\eta \to 0^+`$):

```math
\frac{d\eta}{d\lambda} = \left(-\frac{2\mathcal{G}_{\text{CJ}}}{v_{\text{CJ}}} + O(\eta)\right)\frac{v_{\text{CJ}}\sigma_{\text{CJ}}}{\eta} \implies \frac{d(\eta^2)}{d\lambda} = -4\,\mathcal{G}_{\text{CJ}}\,\sigma_{\text{CJ}} + O(\eta). \qquad \text{(2)}
```

Integroimalla yhtälö (2) välillä $`[\lambda, 1]`$ ehdolla $`\eta(1) = 0`$ ja käyttämällä relaatiota $`c - u = c(1 - M) = \frac{c_{\text{CJ}}}{2}\eta + O(\eta^2)`$ saadaan **Lause 1**:

```math
\boxed{\eta(\lambda) = 2\sqrt{\mathcal{G}_{\text{CJ}}\,\sigma_{\text{CJ}}\,(1 - \lambda)} + O(1 - \lambda), \qquad c(\lambda) - u(\lambda) = c_{\text{CJ}}\sqrt{\mathcal{G}_{\text{CJ}}\,\sigma_{\text{CJ}}\,(1 - \lambda)} + O(1 - \lambda).} \qquad \text{(3)}
```

*Erikoistapaus (ideaalikaasu):* Koska $`\mathcal{G}_{\text{CJ}} = \frac{\gamma+1}{2}`$ ja $`\sigma_{\text{CJ}} = \frac{(\gamma-1)q}{c_{\text{CJ}}^2} = \frac{(M_{\text{CJ}}^2-1)^2}{2(\gamma+1)\tilde{p}_{\text{CJ}}^2}`$, yhtälö (3) antaa $`\eta(\lambda) \sim \frac{M_{\text{CJ}}^2-1}{\tilde{p}_{\text{CJ}}}\sqrt{1-\lambda}`$, mikä yhtyy tarkalleen ideaalikaasun globaaliin eksaktiin muotoon $`\eta(\lambda) = \frac{(M_{\text{CJ}}^2-1)\sqrt{1-\lambda}}{\tilde{p}_{\text{CJ}} + \frac{\gamma}{\gamma+1}(M_{\text{CJ}}^2-1)\sqrt{1-\lambda}}`$. $`\square`$

---

### 3.2 Lause 2: Akustisen horisontin trikotomia ja kriittinen kertaluku $`\nu_c = 1/2`$

Tarkastellaan yleistä reaktiokinetiikkaa, jonka asymptoottinen ehtymiskäyttäytyminen reaktion lopussa ($`\delta \equiv 1 - \lambda \to 0^+`$) on $`r(\lambda) \sim k_{\text{CJ}}\,\delta^\nu`$ ($`\nu \ge 0`$, $`k_{\text{CJ}} > 0`$). Lasketaan kolme perustavaa suuretta:

1. **Reaktiovyöhykkeen pituus** $`x_{\text{CJ}} = \int_0^1 \frac{u(\lambda)}{r(\lambda)}\,d\lambda \sim \frac{c_{\text{CJ}}}{k_{\text{CJ}}}\int_0 \delta^{-\nu}\,d\delta`$:
   - Äärellinen ($`x_{\text{CJ}} < \infty`$) joss $`\nu < 1`$, jolloin etäisyys äänitasosta on $`\xi \equiv x_{\text{CJ}} - x \sim \frac{c_{\text{CJ}}}{(1-\nu)k_{\text{CJ}}}\,\delta^{1-\nu}`$.
   - Ääretön ($`x_{\text{CJ}} = \infty`$) joss $`\nu \ge 1`$.
2. **Paikallinen akustinen pintagravitaatio** $`\kappa(\lambda) \equiv \frac{d(u - c)}{dx} = -\frac{d(c-u)}{d\lambda}\frac{r(\lambda)}{u(\lambda)}`$:
   Differentioimalla (3) saadaan $`-\frac{d(c-u)}{d\lambda} \sim \frac{c_{\text{CJ}}}{2}\sqrt{\mathcal{G}_{\text{CJ}}\sigma_{\text{CJ}}}\,\delta^{-1/2}`$. Kertomalla tekijällä $`r/u \sim (k_{\text{CJ}}/c_{\text{CJ}})\delta^\nu`$ äänennopeus $`c_{\text{CJ}}`$ **supistuu eksaktisti pois**:

   $`\displaystyle \boxed{\kappa(\delta) = \frac{1}{2}\sqrt{\mathcal{G}_{\text{CJ}}\,\sigma_{\text{CJ}}}\,k_{\text{CJ}}\,\delta^{\nu - 1/2} + O(\delta^{\nu}).} \qquad \text{(4)}`$

3. **Ylävirtaan kulkevan $`C_-`$-akustisen signaalin paluuaika äänitasolta shokille:**

   $`\displaystyle \tau_{\text{ac}}(1 - \delta) \equiv \int_0^{x(1-\delta)} \frac{dx}{c(x) - u(x)} = \int_0^{1-\delta} \frac{u(\lambda)}{[c(\lambda) - u(\lambda)]\,r(\lambda)}\,d\lambda \sim \frac{1}{k_{\text{CJ}}\sqrt{\mathcal{G}_{\text{CJ}}\sigma_{\text{CJ}}}}\int_\delta \tilde{\delta}^{-(\nu + 1/2)}\,d\tilde{\delta}. \qquad \text{(5)}`$

Yhtälöistä (4)–(5) ja suhteesta $`v_-(\xi) = c - u \propto \xi^p`$, missä $`p = \frac{1}{2(1-\nu)}`$ ($`\nu < 1`$), syntyy **tyhjentävä kolmijako** kriittisen eksponentin $`\nu_c = 1/2`$ ympärille:

| Regiimi | Reaktiovyöhyke $`x_{\text{CJ}}`$ | Pintagravitaatio $`\kappa_{\text{CJ}}`$ | Paluuaika $`\tau_{\text{ac}}(\delta \to 0^+)`$ | $`C_-`$-karakteristiikan $`\frac{dx}{dt} = -v_-(x)`$ käytös | Linearisoidun Euler-ODE:n erikoispistetyyppi |
| :--- | :--- | :--- | :--- | :--- | :--- |
| **Alikriittinen ($`\nu < 1/2`$)** (esim. $`\nu=0`$ neliöaalto) | Äärellinen ($`x_{\text{CJ}} < \infty`$) | **$`\kappa_{\text{CJ}} = +\infty`$** (singulaarinen; $`p < 1`$) | **Äärellinen ($`\tau_{\text{ac}} < \infty`$!)** | **Peanon epäyksikäsitteisyys** (Lipschitz-ehto rikkoutuu); signaali pakenee $`x_{\text{CJ}}`$:ltä shokille äärellisessä ajassa! | Heikko algebrallinen kulma; ei automaattista rajoittuneisuussuodatusta |
| **Kriittinen ($`\nu = 1/2`$)** (Short ym. 2008) | Äärellinen ($`x_{\text{CJ}} < \infty`$) | **$`\kappa_{\text{CJ}} = \frac{1}{2}\sqrt{\mathcal{G}_{\text{CJ}}\sigma_{\text{CJ}}}\,k_{\text{CJ}} \in (0,\infty)`$** ($`p = 1`$) | **Logaritminen divergenssi** $`\tau_{\text{ac}} \sim \frac{1}{2\kappa_{\text{CJ}}}\ln(1/\delta) = \frac{1}{\kappa_{\text{CJ}}}\ln(L/\xi)`$ | **Eksponentiaalinen irtautuminen** (Schwarzschild-tyyppinen horisontti): $`\xi(t) = \xi_0 e^{+\kappa_{\text{CJ}} t}`$ | **Fuchsin säännöllinen erikoispiste**; Frobenius-spektri $`\{-1 - s/\kappa_{\text{CJ}}, +1, 0, 0\}`$ |
| **Ylikriittinen ($`\nu > 1/2`$)** ($`\nu=\frac{2}{3}, 1, 2`$) | Äärellinen ($`1/2<\nu<1`$) tai $`\infty`$ ($`\nu \ge 1`$) | **$`\kappa_{\text{CJ}} = 0`$ (ekstremaalinen!)** ($`p > 1`$) | **Algebrallinen divergenssi** $`\tau_{\text{ac}} \sim \delta^{-(\nu - 1/2)} \to \infty`$ | **Hidas algebrallinen irtautuminen** (ekstremaalinen horisontti; ei eksponentiaalista punasiirtymää) | **Epäsäännöllinen (oleellinen) erikoispiste**; $`\mathrm{Re}(s) < 0`$ romahtaa oleelliseen spektriin |

**Huomioitava tulos ($`1/2 < \nu < 1`$):** Kiinteiden räjähteiden kutistuvan pallon raepalamismallissa ($`\nu = 2/3`$) reaktio päättyy *äärellisellä etäisyydellä* $`x_{\text{CJ}} < \infty`$, mutta äänitaso on silti **täysin ekstremaalinen ($`\kappa_{\text{CJ}} = 0`$, $`p = 3/2 > 1`$) ja kausaalisesti läpäisemätön ($`\tau_{\text{ac}} \sim \delta^{-1/6} \to \infty`$)**. Vastaavasti $`\nu < 1/2`$ -malleissa (kuten $`\nu = 0`$ askelpolttomallissa) kausaalieristys rikkoutuu kirjaimellisesti: koska $`v_-(\xi) \propto \xi^{1/2}`$ ei ole Lipschitz-jatkuva pisteessä $`\xi = 0`$, yhtälöllä $`\frac{d\xi}{dt} = v_-(\xi)`$ on alkuarvolle $`\xi(0) = 0`$ sekä triviaali ratkaisu $`\xi(t) \equiv 0`$ että irtautuva ratkaisu $`\xi(t) \propto t^2`$, joka saavuttaa shokin äärellisessä ajassa $`\tau_{\text{ac}} < \infty`$.

---

### 3.3 Eksakti $`4\times 4`$-linearisoidun reaktiivisen Euler-järjestelmän Frobenius-spektri pisteessä $`\nu = 1/2`$

Tarkastellaan täyttä 1D-epästationaarista reaktiivista Euler-järjestelmää shokkiin sidotussa koordinaatistossa tilavektorille $`\mathbf{y} = (\rho, u, p, \lambda)^T`$:

```math
\partial_t \mathbf{y} + \mathbf{A}(\mathbf{y})\partial_x \mathbf{y} = \mathbf{S}(\mathbf{y}), \qquad \mathbf{A} = \begin{pmatrix} u & \rho & 0 & 0 \\ 0 & u & 1/\rho & 0 \\ 0 & \rho c^2 & u & 0 \\ 0 & 0 & 0 & u \end{pmatrix}, \qquad \mathbf{S} = \begin{pmatrix} 0 \\ 0 \\ \rho c^2 \dot{\sigma} \\ r \end{pmatrix}.
```

Linearisoimalla stationaarisen ZND-taustan $`\bar{\mathbf{y}}(x)`$ ympärille normaalimoodilla $`\delta\mathbf{y}(x,t) = \hat{\mathbf{y}}(x)e^{st}`$ saadaan $`\mathbf{A}(\bar{\mathbf{y}})\hat{\mathbf{y}}' + \mathbf{B}(x, s)\hat{\mathbf{y}} = \mathbf{0}`$, missä $`\mathbf{B}(x,s) = s\mathbf{I} + \frac{\partial(\mathbf{A}\bar{\mathbf{y}}')}{\partial\mathbf{y}} - \frac{\partial\mathbf{S}}{\partial\mathbf{y}}`$.

Kirjoitetaan ylävirran akustinen $`C_-`$-karakteristikkarivi (rivi 3 minus $`\bar{\rho}\bar{c}\times`$ rivi 2) muuttujaan $`\psi_- \equiv \hat{p} - \bar{\rho}\bar{c}\hat{u}`$:

```math
(\bar{u} - \bar{c})\psi_-' + s\psi_- + (\hat{u} - \hat{c})(\bar{p}' - \bar{\rho}\bar{c}\bar{u}') = \delta(\rho c^2 \dot{\sigma}) + O(\bar{u} - \bar{c}). \qquad \text{(6)}
```

Stationaarisesta liikemääräyhtälöstä $`\bar{p}' = -\bar{\rho}\bar{u}\bar{u}'`$ seuraa äänitasolla $`\bar{u} = \bar{c}`$ tarkasti $`\bar{p}' - \bar{\rho}\bar{c}\bar{u}' = -2\bar{\rho}\bar{c}\bar{u}'`$. Toisaalta $`C_-`$-ominaismoodille ($`\hat{p} + \bar{\rho}\bar{c}\hat{u} = 0`$, $`\hat{p} - \bar{c}^2\hat{\rho} = 0`$, $`\hat{\lambda} = 0`$) pätee $`\hat{p} = \frac{1}{2}\psi_-`$, $`\hat{u} = -\frac{1}{2\bar{\rho}\bar{c}}\psi_-`$, $`\hat{\rho} = \frac{1}{2\bar{c}^2}\psi_-`$ ja Thompsonin perusderivaatan määritelmästä

```math
\hat{c} = \frac{\bar{c}}{\bar{\rho}}(\mathcal{G} - 1)\hat{\rho} = \frac{\mathcal{G} - 1}{2\bar{\rho}\bar{c}}\psi_- \implies \hat{u} - \hat{c} = -\frac{\mathcal{G}}{2\bar{\rho}\bar{c}}\psi_-. \qquad \text{(7)}
```

Sijoittamalla (7) yhtälöön (6) saadaan taustagradienttitermin **eksakti yleisen tilanyhtälön arvo**:

```math
(\hat{u} - \hat{c})(\bar{p}' - \bar{\rho}\bar{c}\bar{u}') = +\mathcal{G}_H \bar{u}'_H \, \psi_- = +\kappa_H \, \psi_- \qquad \text{(8)}
```

(sillä Rayleigh-suoran isentropin sivuamisen vuoksi $`\kappa_H = \bar{u}'_H - \bar{c}'_H = \bar{u}'_H - (1-\mathcal{G}_H)\bar{u}'_H = \mathcal{G}_H\bar{u}'_H`$ kun $`b_* = 0`$).

Juuri pisteessä $`\nu = 1/2`$ pätee $`\bar{u} - \bar{c} = -\kappa_{\text{CJ}}\xi + O(\xi^2)`$ ($`\xi = x_{\text{CJ}} - x > 0`$), ja koska $`\delta = 1 - \lambda \propto \xi^2`$, reaktionopeuden tiladerivaatat $`\partial r/\partial\rho, \partial r/\partial p \propto \xi \to 0`$ häviävät horisontilla mielivaltaisella Arrheniuksen aktivointienergialla $`E`$! Ainoastaan $`\partial r/\partial\lambda = -\frac{1}{2}k_{\text{CJ}}\delta^{-1/2} = -\frac{u_{\text{CJ}}}{\xi}`$ pysyy $`O(\xi^{-1})`$-suuruisena yläkolmiolohkona rivillä 4. Tästä seuraa residymatriisin $`\mathbf{M}_\xi \equiv \lim_{\xi\to 0^+} \xi\mathbf{A}^{-1}\mathbf{B}`$ **eksakti $`4\times 4`$-Frobenius-spektri** kaikille $`E \ge 0`$:

```math
\boxed{\mathrm{spec}(\mathbf{M}_\xi) = \left\{\, -1 - \frac{s}{\kappa_{\text{CJ}}},\;\; +1,\;\; 0,\;\; 0 \,\right\}.} \qquad \text{(9)}
```

Yleiselle $`\nu`$-arvolle (yhtälön (6) + (8) Liouville–Green-ratkaisu $`\frac{d}{dx}[v_-(x)\psi_-(x)] = \frac{s}{v_-(x)}[v_-(x)\psi_-(x)]`$) akustinen $`C_-`$-haara noudattaa lähellä horisonttia suljettua muotoa

```math
\psi_-(x) \propto \frac{1}{c(x) - u(x)}\exp\!\left(s\int_{x_0}^x \frac{dx'}{c(x') - u(x')}\right) = \frac{1}{v_-(x)}e^{s\,\tau_{\text{ac}}(x)}. \qquad \text{(10)}
```

Kaava (10) selittää välittömästi spektrisiirtymän:
- Kun $`\nu = 1/2`$, $`\psi_-(\xi) \propto \xi^{-1 - s/\kappa_{\text{CJ}}}`$. $`L^\infty`$-rajoittuneisuus vaatii $`\mathrm{Re}(s) \le -\kappa_{\text{CJ}}`$, äärellinen $`L^2`$-akustinen energia ($`\int |\psi_-|^2 d\xi < \infty`$) vaatii $`\mathrm{Re}(s) < -\frac{1}{2}\kappa_{\text{CJ}}`$ ja $`C^1`$-jatkuvuus vaatii $`\mathrm{Re}(s) \le -2\kappa_{\text{CJ}}`$. Koko kaistassa $`-\kappa_{\text{CJ}} < \mathrm{Re}(s) < 0`$ (tai $`L^2`$:ssa $`-\frac{1}{2}\kappa_{\text{CJ}} < \mathrm{Re}(s) < 0`$) tuleva $`C_-`$-haara divergoi, joten takarajan rajoittuneisuusehto poistaa sen yksikäsitteisesti ja sallii **eristettyjen vaimenevien diskreettien ominaismoodien** olemassaolon!
- Kun $`\nu > 1/2`$ ($`\kappa_{\text{CJ}} = 0`$), $`\tau_{\text{ac}}(\xi) \propto \xi^{-\frac{2\nu-1}{2(1-\nu)}}`$ (tai $`e^{x/(2\ell_r)}`$ kun $`\nu = 1`$) divergoi niin nopeasti, että jokaisella $`\mathrm{Re}(s) < 0`$ tekijä $`e^{s\tau_{\text{ac}}}`$ vaimenee **yli-eksponentiaalisesti** ($`\psi_- \to 0`$ ja kaikki derivaatat $`\to 0`$)! Tällöin takarajan rajoittuneisuusehto menettää yhden reunaehdon koko vasemmassa puolitasossa $`\mathrm{Re}(s) < 0`$: **koko avoin vasen puolitaso romahtaa oleelliseen spektriin** eikä säännöllisiä eristettyjä vaimenevia moodeja voi syntyä.

---

### 3.4 Lause 3 ja Lause 4: Spontaani ekstremaalisuuden rikkoutuminen, yleinen raja $`\kappa_* > \mu_{\text{chem}}`$ ja $`L^2`$-ylitys

#### (a) Kaksivaiheinen patologinen (ominaisarvo-) detonaatio ($`A \xrightarrow{k_1} B \xrightarrow{k_2} C`$)

Tarkastellaan polytrooppisessa ideaalikaasussa ($`b_* = 0`$; dimensioton $`E_i/T \equiv E_i/(R_u T)`$; yleisen tilanyhtälön $`b_* \neq 0`$ -tapaus annetaan huomautuksessa alla, kun taas Lauseet 1–2 ja (16) pätevät mielivaltaiselle säännölliselle tilanyhtälölle) peräkkäistä eksotermis–endotermistä kinetiikkaa, jossa kokonaislämmönvapautuminen on $`Q_{\text{net}} = q_1\lambda_1 - |q_2|\lambda_2`$ ($`q_1 > |q_2| > 0`$) ja Arrheniuksen nopeuslait ovat $`r_1 = k_1 e^{-E_1/T}(1-\lambda_1)`$, $`r_2 = k_2 e^{-E_2/T}(\lambda_1 - \lambda_2)`$. *(Rinnakkaisessa kinetiikassa $`\alpha_{\text{chem}} \propto k_{f,1} - k_{f,2}`$, joten $`\alpha_{\text{chem}} > 0`$ vaatii tällöin erillisen satulapisteoletuksen, ks. alla.)* Patologisen detonaation sisäisessä äänisatulapisteessä $`x_*`$ toteutuvat samanaikaisesti $`\eta_* = 0`$ ja $`\dot{\sigma}_* = \frac{\gamma-1}{c_*^2}(q_1 r_{1,*} - |q_2|r_{2,*}) = 0`$, jossa molemmat nopeudet ovat aidosti positiivisia ($`q_1 r_{1,*} = |q_2|r_{2,*} > 0`$).

Differentioimalla stationaarinen ZND-yhtälö $`\eta u_x = \dot{\sigma}`$ satulapisteessä (käyttäen Rayleigh-suoran $`M=1`$-identiteettiä $`T_x/T = -(\gamma-1)u_x/u`$ sekä $`\eta_x = -2\mathcal{G}_* u_x / u_*`$) saadaan eksakti toisen asteen yhtälö nopeusgradientille $`u_{x,*}`$ ja siten akustiselle pintagravitaatiolle $`\kappa_* = \mathcal{G}_* u_{x,*}`$:

```math
\boxed{\kappa_*^2 - \mu_{\text{chem}}\,\kappa_* - \frac{\mathcal{G}_*\,\alpha_{\text{chem}}}{2} = 0 \implies \kappa_* = \frac{\mu_{\text{chem}} + \sqrt{\mu_{\text{chem}}^2 + 2\,\mathcal{G}_*\,\alpha_{\text{chem}}}}{2} = \sqrt{\frac{\mathcal{G}_*\,\alpha_{\text{tot}}}{2}} > 0,} \qquad \text{(11)}
```

jossa vakiolämpötilainen termisyyden kääntymisnopeus on (sijoittamalla $`q_1 r_{1,*} = |q_2|r_{2,*}`$ ja $`r_k \equiv k_{f,2}/k_{f,1}`$)

```math
\alpha_{\text{chem}} \equiv -\left(\frac{\partial\dot{\sigma}}{\partial t}\right)_T\Big|_* = \frac{\gamma-1}{c_*^2}\!\left[q_1 k_{f,1}r_{1,*} + |q_2|k_{f,2}(r_{1,*}-r_{2,*})\right] = \frac{\gamma-1}{c_*^2}\,k_{f,1}r_{1,*}\!\left[q_1 - r_k(q_1 - |q_2|)\right] > 0,
```

kokonaiskääntymisnopeus pitkin virtausta on $`\alpha_{\text{tot}} \equiv -u_*(d\dot{\sigma}/dx)_* = \alpha_{\text{chem}} + 2\mu_{\text{chem}}\kappa_*/\mathcal{G}_*`$, ja **termoakustinen Rayleigh-siirtymä** $`\mu_{\text{chem}}`$ äänitasolla (polytrooppiselle ideaalikaasulle) on

```math
\boxed{\mu_{\text{chem}} \equiv \left.\frac{\delta(\rho c^2 \dot{\sigma})}{\psi_-}\right|_{C_-,\,x_*} = \frac{(\gamma - 1)^2\,q_1 r_{1,*}}{2\,c_*^2 T_*}\,(E_1 - E_2) = \frac{\gamma - 1}{2}\,\dot{\sigma}_{1,*}\,\frac{E_1 - E_2}{T_*}.} \qquad \text{(12)}
```

*Todistus ehdolle $`\alpha_{\text{chem}} > 0`$:* (i) Yleisesti toisen asteen satulayhtälön (11) (sekä $`b_* \neq 0`$ -yleistyksen muuttujalle $`X \equiv \mathcal{G}_* u_{x,*}`$) Vietan juurten tulo on $`X_+ X_- = -\frac{1}{2}\mathcal{G}_*\alpha_{\text{chem}}`$, joten $`\mathcal{G}_*\alpha_{\text{chem}} > 0`$ on eksaktisti ekvivalentti sen kanssa, että äänipiste on hyperbolinen satulapiste (vastakkaismerkkiset reaalijuuret, mikä tarvitaan yksikäsitteiselle ominaisarvonopeudelle $`D_*`$) solmupisteen sijaan. (ii) Lisäksi peräkkäiselle $`A\to B\to C`$-kinetiikalle $`\alpha_{\text{chem}} > 0`$ pätee *ehdoitta*: koska patologisessa satulassa nettolämmönvapautuminen ylittää tasapainoarvon ($`Q_* \equiv q_1\lambda_{1,*} - |q_2|\lambda_{2,*} > Q_{\text{eq}} = q_1 - |q_2|`$), ehdosta $`q_1 r_{1,*} = |q_2|r_{2,*}`$ seuraa $`\lambda_{1,*} = \frac{q_1 - r_k Q_*}{q_1 - r_k(q_1 - |q_2|)}`$. Jos $`q_1 - r_k(q_1 - |q_2|) \le 0`$, niin $`q_1 - r_k Q_* < q_1 - r_k(q_1 - |q_2|) \le 0`$, jolloin $`\lambda_{1,*} > 1`$ (tai $`\infty`$) eikä fysikaalista juurta $`\lambda_{1,*} \in (0, 1)`$ ole olemassa. Siksi $`q_1 - r_k(q_1 - |q_2|) > 0`$ ja $`\alpha_{\text{chem}} > 0`$. $`\square`$

Sijoittamalla (8) ja (12) täyden $`5\times 5`$-linearisoidun Euler-järjestelmän $`C_-`$-yhtälöön (6) saadaan satulapisteen eksakti Frobenius-eksponentti (kun $`b_* = 0`$):

```math
\boxed{r_{\text{Frob}}(s) = -1 - \frac{s - \mu_{\text{chem}}}{\kappa_*}.} \qquad \text{(13)}
```

**Lause 4 (Universaali termoakustinen horisonttiraja $`b_* = 0`$ -tapauksessa ja $`L^2`$-säännöllisyysylitys).**
1. Kun jäätynyt äänennopeus ei riipu eksplisiittisesti koostumuksesta vakiossa $`(p, v)`$ ($`b_* = 0`$), jokaisessa patologisessa satulassa $`\mathcal{G}_* > 0`$ ja $`\alpha_{\text{chem}} > 0`$ (yllä todistettu), jolloin yhtälöstä (11) seuraa **identtisesti kaikille aktivointienergioille $`E_1, E_2`$ ja kaikille reaktioparametreille**:

   $`\displaystyle \kappa_* - \mu_{\text{chem}} = \frac{\sqrt{\mu_{\text{chem}}^2 + 2\,\mathcal{G}_*\,\alpha_{\text{chem}}} - \mu_{\text{chem}}}{2} > 0 \implies s_{L^\infty} \equiv \mu_{\text{chem}} - \kappa_* < 0 \quad \text{AINA kun } b_* = 0! \qquad \text{(14)}`$

   Paikallinen termoakustinen Rayleigh-vahvistus äänitasolla ($`\mu_{\text{chem}} > 0`$) ei voi siis tapauksessa $`b_* = 0`$ **koskaan** työntää $`L^\infty`$-rajoittuneisuusrajaa epästabiiliin puolitasoon $`\mathrm{Re}(s) \ge 0`$.
2. Sen sijaan $`L^2`$-energianormin raja $`s_{L^2} \equiv \mu_{\text{chem}} - \frac{1}{2}\kappa_*`$ ylittää imaginaariakselin ($`r_{\text{Frob}}(0) > -1/2`$) täsmälleen ehdolla

   $`\displaystyle 2\mu_{\text{chem}} > \kappa_* \iff 3\mu_{\text{chem}} > \sqrt{\mu_{\text{chem}}^2 + 2\mathcal{G}_*\alpha_{\text{chem}}} \iff \boxed{\mu_{\text{chem}} > \frac{1}{2}\sqrt{\mathcal{G}_*\,\alpha_{\text{chem}}} \quad (\text{vaatii } E_1 > E_2).} \qquad \text{(15)}`$

   - Kun **$`E_2 > E_1`$** (endoterminen nielu lämpötilaherkempi — kuten **tyypin Ia supernovien** fotodisintegraatio): $`\mu_{\text{chem}} < 0`$ (paikallinen anti-Rayleigh-vaimennus), jolloin $`r_{\text{Frob}}(0) < -1`$ ja stabiilien diskreettien moodien spektrirako **levenee** ($`s_{L^\infty} = -(\kappa_* + |\mu_{\text{chem}}|)`$).
   - Kun **$`E_1 > E_2`$** (eksoterminen sidoskatkeaminen lämpötilaherkempi kuin matalan kynnyksen kondensoituminen/nielu — kuten **tiiviin aineen hiiliklusterointi**, Shaw & Johnson 1987): $`\mu_{\text{chem}} > 0`$, spektrirako **kapenee**, ja ehdon (15) täyttyessä neutraalin/heikosti kasvavan moodin singulaarinen $`C_-`$-haara $`\psi_- \propto \xi^{r_{\text{Frob}}}`$ muuttuu **neliöintegroituvaksi ($`L^2`$)** vaikka sen amplitudi edelleen divergoi ($`r_{\text{Frob}} \in (-1/2, 0)`$).

*(Huomautus koostumuksesta riippuvasta jäätyneestä äänennopeudesta $`b_* \neq 0`$:* Jos $`c = c(p, v, \boldsymbol{\lambda})`$ riippuu eksplisiittisesti koostumuksesta vakiossa $`(p, v)`$, eli $`b_* \equiv \sum_i (\partial\eta/\partial\lambda_i)_{p,v,*} r_{i,*} = \frac{2}{c_*}\sum_i(\partial c/\partial\lambda_i)_{p,v,*} r_{i,*} \neq 0`$ (esim. koostumuksesta riippuva adiabaattieksponentti $`\gamma(\lambda_1,\lambda_2)`$ tai muuttuva moolimassa), niin akustinen pintagravitaatio on $`\kappa_* = \mathcal{G}_* u_{x,*} - \frac{1}{2}b_*`$. Suhteesta $`2(\kappa_* - \mu_{\text{chem}})(\kappa_* + \frac{1}{2}b_*) = \mathcal{G}_*\alpha_{\text{chem}}`$ seuraa yhä $`\kappa_* = \frac{1}{4}(-b_* + 2\mu_{\text{chem}} + \sqrt{(b_* + 2\mu_{\text{chem}})^2 + 8\mathcal{G}_*\alpha_{\text{chem}}}) > \mu_{\text{chem}}`$ kaikilla $`b_* \in \mathbb{R}`$, kun $`\mathcal{G}_*\alpha_{\text{chem}} > 0`$. **Linearisoidussa $`C_-`$-yhtälössä (6)–(8)** pätee kuitenkin $`C_-`$-ominaismoodille $`\hat{\lambda}_i = 0`$, joten taustagradienttitermi pysyy muodossa $`+\mathcal{G}_* u_{x,*}\psi_- = +(\kappa_* + \frac{1}{2}b_*)\psi_-`$ (eikä $`+\kappa_*\psi_-`$!). Siten täyden $`5\times 5`$-järjestelmän eksakti Frobenius-eksponentti siirtyy muotoon

```math
r_{\text{Frob}}(s) = -\frac{s + \mathcal{G}_* u_{x,*} - \mu_{\text{chem}}}{\kappa_*} = -1 - \frac{s - \mu_{\text{chem}} + \frac{1}{2}b_*}{\kappa_*}, \qquad \text{(13b)}
```

jolloin $`L^\infty`$-raja on $`s_{L^\infty} = \mu_{\text{chem}} - (\kappa_* + \frac{1}{2}b_*) = \mu_{\text{chem}} - X`$, missä $`X \equiv \mathcal{G}_* u_{x,*} > 0`$ on yhtälön $`P(X) \equiv 2X^2 - (2\mu_{\text{chem}} + b_*)X - \mathcal{G}_*\alpha_{\text{chem}} = 0`$ positiivinen juuri. Koska $`P(\mu_{\text{chem}}) = -(\mathcal{G}_*\alpha_{\text{chem}} + b_*\mu_{\text{chem}})`$ ja negatiivinen juuri $`X_- < 0`$, pätee eksakti ekvivalenssi $`s_{L^\infty} > 0 \iff (\mu_{\text{chem}} > 0 \text{ ja } \mathcal{G}_*\alpha_{\text{chem}} + b_*\mu_{\text{chem}} < 0)`$. Näin ollen kun $`b_* \ge 0`$ tai $`\mu_{\text{chem}} \le 0`$, $`s_{L^\infty} < 0`$ säilyy; mutta kun **$`b_* < 0`$** (reaktio pienentää jäätynyttä äänennopeutta vakiossa $`(p,v)`$) ja $`|b_*|\mu_{\text{chem}} > \mathcal{G}_*\alpha_{\text{chem}}`$, $`L^\infty`$-raja ylittää nollan ($`s_{L^\infty} > 0`$, $`r_{\text{Frob}}(0) > 0`$) aidossa hyperbolisessa satulassa ($`\alpha_{\text{chem}} > 0`$). Tämä $`b_*`$-siirtymä ja $`s_{L^\infty} > 0`$ -ylitys on verifioitu $`5\times 5`$-matriisilaskulla Taulukossa 4B.)

#### (b) Kvasi-1D kaareva ZND-detonaatio (DSD, geometrinen kaarevuus $`K > 0`$, yleinen $`\nu \ge 1/2`$)

Kaarevalle detonaatiorintamalle (kaarevuus $`K = j/R > 0`$, $`j=1`$ sylinteri, $`j=2`$ pallo; Stewart & Bdzil 1988; Watt & Sharpe 2004) virtausviivojen divergenssi tuottaa efektiivisen termisyyden $`\dot{\sigma}_{\text{eff}} = \dot{\sigma} - K(D - u)`$ ja jatkuvuuslähteen $`-K\rho(D - u)`$. Sisäisessä äänisatulassa $`\dot{\sigma}_* = K(D_* - c_*)`$, jolloin $`1 - \lambda_* = \left[\frac{K(D_{\text{CJ}}-c_{\text{CJ}})}{\sigma_{\text{CJ}}k_{\text{CJ}}}\right]^{1/\nu} + O(K^{1/\nu+1})`$. Differentioimalla $`\dot{\sigma}_{\text{eff}}`$ saadaan $`\alpha_* \sim \nu \sigma_{\text{CJ}}^{\frac{1-\nu}{\nu}} k_{\text{CJ}}^{\frac{1}{\nu}} [K(D_{\text{CJ}}-c_{\text{CJ}})]^{\frac{2\nu-1}{\nu}}`$ ja yleinen kaarevuuden ekstremaalisuuden rikkoutumislaki kaikille $`\nu \ge 1/2`$:

```math
\boxed{\kappa_*(K) = \sqrt{\frac{\nu\,\mathcal{G}_{\text{CJ}}}{2}}\;\sigma_{\text{CJ}}^{\frac{1-\nu}{2\nu}}\;k_{\text{CJ}}^{\frac{1}{2\nu}}\;\big[(D_{\text{CJ}} - c_{\text{CJ}})\,K\big]^{1 - \frac{1}{2\nu}} + O(K), \qquad \beta_K(\nu) \equiv 1 - \frac{1}{2\nu}.} \qquad \text{(16)}
```

Tarkistus rajatapauksissa:
- $`\nu = 1/2 \implies \beta_K = 0`$: palauttaa identtisesti tasodetonaation arvon $`\kappa_{\text{CJ}} = \frac{1}{2}\sqrt{\mathcal{G}_{\text{CJ}}\sigma_{\text{CJ}}}\,k_{\text{CJ}}`$!
- $`\nu = 2/3`$ (tiiviin aineen kutistuva pallo): $`\beta_K = \mathbf{1/4} \implies \kappa_*(K) \propto K^{1/4}`$.
- $`\nu = 1`$ (kaasun 1. kertaluvun Arrhenius): $`\beta_K = \mathbf{1/2} \implies \kappa_*(K) = \sqrt{\frac{1}{2}\mathcal{G}_{\text{CJ}}k_{\text{CJ}}(D_{\text{CJ}}-c_{\text{CJ}})K} + O(K)`$.
- $`\nu = 2`$ (bimolekulaarinen $`^{12}\text{C}+{}^{12}\text{C}`$): $`\beta_K = \mathbf{3/4} \implies \kappa_*(K) \propto K^{3/4}`$.

Polytrooppisessa ideaalikaasussa (dimensioton $`E/T \equiv E/(R_u T)`$; yleisen tilanyhtälön kaarevuuslaki (16) pätee sen sijaan mille tahansa säännölliselle tilanyhtälölle $`b_* = 0`$) täyden $`4\times 4`$-linearisoidun kaarevan Euler-järjestelmän eksakti Frobenius-eksponentti satulapisteessä on yleiselle kertaluvulle $`\nu > 0`$ muotoa $`r_{\text{Frob}}(s) = -1 - \frac{s - \mu_{\text{curved}}}{\kappa_*}`$, missä $`\kappa_* = \mathcal{G}_* u_{x,*} - \frac{1}{2}K(D_* - c_*)`$ ja

```math
\mu_{\text{curved}} = \frac{1}{2}K(D_* - c_*)\!\left[(\gamma - 1)\!\left(\frac{E}{T_*} - 1\right) - 1\right] - \frac{1}{2}K c_*. \qquad \text{(17)}
```

#### (c) Kontrasti deflagraatioon

Miksi mikään edellä johdetusta akustisen horisontin rakenteesta ei päde **deflagraatiolle**?
1. **Heikko (alisooninen) deflagraatio** ($`M_1 < 1`$, $`M_2 < 1`$): virtaus pysyy kaikkialla alisoonisena ($`\eta = 1 - M^2 > 0`$), joten akustista horisonttia $`u = c`$ ei koskaan synny; painehäiriöt välittyvät vapaasti molempiin suuntiin koko palamisvyöhykkeen läpi.
2. **CJ-deflagraatio** ($`M_1 < 1`$, $`M_2 = 1`$): vaikka palamistuotteet saavuttavat äänennopeuden, itse liekkirintaman etenemismekanismi ei ole hyperbolinen shokki–reaktio-kytkentä vaan **parabolinen lämmönjohtuminen ja diffuusio** ($`\nabla\cdot(\lambda_{\text{th}}\nabla T)`$). Parabolinen diffuusio-operaattori kytkee aaltorintaman etu- ja takaosan äärettömällä signaalinopeudella (tai Navier–Stokes-viskositeetilla), tuhoten ZND-mallin puhtaan hyperbolisen $`C_-`$-tapahtumahorisontin (vrt. Liberati, Sonego & Visser 2000: viskositeetti rikkoo akustisen Lorentz-invarianssin).

---

## 4. Numeerinen verifiointi (`verify_novel_observation.py`)

Kaikki lauseet 1–4 tarkistettiin täsmällisesti itseään verifioivalla NumPy-ohjelmalla `verify_novel_observation.py` (kaikki `assert`-ehdot läpäisty ilman varoituksia).

### 4.1 Taulukko 1: Yleisen tilanyhtälön neliöjuurilaki (Lause 1) ja $`\nu = 1/2`$ pintagravitaatio (Lause 2)

Testattu kolmella rakenteellisesti erilaisella tilanyhtälöllä: (A) ideaalikaasu, (B) Noble–Abel-kovolyymitilanyhtälö ($`b > 0`$, tilasta riippuva $`\mathcal{G}(v)`$) ja (C) ideaalikaasu + mustan kappaleen säteilypaine $`p = \rho RT + \frac{a}{3}T^4`$ (tyypin Ia supernovan plasma, jossa sekä adiabaattieksponentti $`\Gamma_1(\beta_r)`$ että $`\mathcal{G}(\beta_r)`$ muuttuvat tilan mukana; $`\mathcal{G}_{\text{CJ}}`$ laskettu suoraan numeerisesta isentropin toisesta derivaatasta):

| Tilanyhtälö (EOS) | $`\beta_{\text{CJ}}`$ / $`\Gamma_1`$ | $`\mathcal{G}_{\text{CJ}}`$ | $`\sigma_{\text{CJ}}`$ | Neliöjuurilain suhteellinen virhe | $`\kappa_{\text{CJ}}(\nu=\frac{1}{2})`$ (teoria) | $`\kappa_{\text{CJ}}`$ suhteellinen virhe |
| :--- | :--- | :---: | :---: | :---: | :---: | :---: |
| Ideaalikaasu ($`\gamma = 1.4`$, $`q=7`$) | $`1.000`$ / $`1.4000`$ | $`1.20000`$ | $`0.45261`$ | $`3.68\times 10^{-6}`$ | $`0.3684857`$ | $`3.35\times 10^{-8}`$ |
| Ideaalikaasu ($`\gamma = 4/3`$, $`q=40/3`$) | $`1.000`$ / $`1.3333`$ | $`1.16667`$ | $`0.53642`$ | $`3.96\times 10^{-6}`$ | $`0.3955443`$ | $`4.08\times 10^{-8}`$ |
| Ideaalikaasu ($`\gamma = 5/3`$, $`q=5`$) | $`1.000`$ / $`1.6667`$ | $`1.33333`$ | $`0.37059`$ | $`3.51\times 10^{-6}`$ | $`0.3514682`$ | $`3.38\times 10^{-8}`$ |
| Noble–Abel ($`\gamma=1.4`$, $`b=0.25`$) | — | $`1.85400`$ | $`0.31320`$ | $`1.57\times 10^{-6}`$ | $`0.3810074`$ | $`1.44\times 10^{-8}`$ |
| Noble–Abel räjähde ($`\gamma=2.8`$, $`b=0.35`$) | — | $`3.28415`$ | $`0.13692`$ | $`1.87\times 10^{-6}`$ | $`0.3352850`$ | $`1.84\times 10^{-8}`$ |
| Kaasu + säteily ($`a_{\text{rad}}=0.05`$, $`q=25`$) | $`0.4055`$ / $`1.4062`$ | $`1.20176`$ | $`0.49038`$ | $`3.75\times 10^{-5}`$ | — | — |
| Kaasu + säteily ($`a_{\text{rad}}=0.50`$, $`q=40`$) | $`0.1944`$ / $`1.3667`$ | $`1.18305`$ | $`0.56018`$ | $`4.02\times 10^{-5}`$ | — | — |
| Kaasu + säteily ($`a_{\text{rad}}=2.00`$, $`q=80`$) | $`0.0890`$ / $`1.3484`$ | $`1.17411`$ | $`0.59831`$ | $`4.16\times 10^{-5}`$ | — | — |

### 4.2 Taulukko 2: Kriittinen reaktiokertaluku $`\nu_c = 1/2`$ ja $`4\times 4`$-Frobenius-spektri

Ideaalikaasussa ($`\gamma = 1.4`$, $`q/c_1^2 = 5`$, $`M_{\text{CJ}} = 3.39310`$, $`k = 1`$, $`\kappa_{\text{CJ}}(\frac{1}{2}) = 0.368486`$):

| $`\nu`$ | $`x(1-10^{-4})`$ | $`x(1-10^{-12})`$ | $`\tau_{\text{ac}}(1-10^{-4})`$ | $`\tau_{\text{ac}}(1-10^{-8})`$ | $`\tau_{\text{ac}}(1-10^{-12})`$ | Horisonttiluokka |
| :---: | :---: | :---: | :---: | :---: | :---: | :--- |
| $`0.000`$ | $`1.4686`$ | $`1.4689`$ | $`2.2319`$ | $`2.2587`$ | **$`2.2590`$** | Singulaarinen ($`\kappa=\infty`$, **äärellinen $`\tau_{\text{ac}}`$**) |
| $`0.250`$ | $`2.0910`$ | $`2.0943`$ | $`4.2953`$ | $`4.7833`$ | **$`4.8322`$** | Singulaarinen ($`\kappa=\infty`$, **äärellinen $`\tau_{\text{ac}}`$**) |
| **$`0.500`$** | $`3.3974`$ | $`3.4470`$ | $`11.6559`$ | $`24.1469`$ | $`36.6444`$ | **Kriittinen** ($`\frac{d\tau_{\text{ac}}}{d\ln(1/\delta)} = 1.356898`$ vs. $`\frac{1}{2\kappa_{\text{CJ}}} = 1.356905`$, virhe $`5.3\times 10^{-6}`$) |
| $`2/3`$ | $`5.2832`$ | **$`5.6280`$** | $`28.4765`$ | $`166.0448`$ | $`804.7838`$ | **Ekstremaalinen, äärellinen $`x_{\text{CJ}}`$**, algebrallinen $`\tau_{\text{ac}}\propto \delta^{-1/6}`$ |
| $`1.000`$ | $`19.8839`$ | $`65.6701`$ | $`265.2382`$ | $`2.71\times 10^4`$ | $`2.71\times 10^6`$ | Ekstremaalinen ($`\kappa = 0`$, $`x_{\text{CJ}}=\infty`$, $`\tau_{\text{ac}}\propto\delta^{-1/2}`$) |
| $`2.000`$ | $`2.46\times 10^4`$ | $`2.49\times 10^{12}`$ | $`9.01\times 10^5`$ | $`9.05\times 10^{11}`$ | $`9.05\times 10^{17}`$ | Ekstremaalinen ($`\kappa = 0`$, $`x_{\text{CJ}}=\infty`$, $`\tau_{\text{ac}}\propto\delta^{-3/2}`$) |

Täyden $`4\times 4`$-linearisoidun Euler-residymatriisin $`\mathbf{M}_\xi`$ tarkistus pisteessä $`\nu = 1/2`$ vahvistaa kaavan (9) sekä $`E=0`$:lla että Arrheniuksella $`E = 5.0`$ ($`\kappa_{\text{CJ}} = 0.118853`$): esimerkiksi arvolla $`E=5.0`$, $`s = 2 + 1.5i`$ numeerinen ominaisarvo on $`r_1 = -17.827493 - 12.620620i`$ vs. eksakti $`-1 - s/\kappa_{\text{CJ}} = -17.827506 - 12.620630i`$ (virhe $`1.68\times 10^{-5}`$), ja kemiallinen moodi $`r_2 = +1.000129 \approx +1`$. Arvolla $`s = -0.3`$ (vaimeneva moodi, jossa $`|s| > \kappa_{\text{CJ}}`$) $`r_1 = +1.524143 > 0`$, eli tuleva $`C_-`$-haara on rajoitettu (oleellisen spektrin sisällä).

### 4.3 Taulukko 3: Kvasi-1D kaareva ZND-detonaatio (DSD) — ekstremaalisuuden rikkoutuminen

Ideaalikaasussa ($`\gamma=1.4`$, $`q/c_1^2=5`$, $`\nu=1`$, $`E=2.0`$, taso-CJ: $`D_{\text{CJ}} = 4.014773`$, $`c_{\text{CJ}} = 2.487247`$, analyyttinen esikerroin $`C_{\text{asymp}} = \sqrt{\frac{1}{2}\mathcal{G}_{\text{CJ}}k_{\text{CJ}}(D_{\text{CJ}}-c_{\text{CJ}})} = 0.763463`$):

| Kaarevuus $`K`$ | $`D_*/D_{\text{CJ}}`$ | $`\kappa_*(K)`$ | $`\kappa_*(K)/\sqrt{K}`$ | $`4\times 4`$ ominaisarvo ($`s=0.5`$) | Ennuste $`-1 - \frac{s-\mu_{\text{curved}}}{\kappa_*}`$ | Suhteellinen virhe |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| $`10^{-5}`$ | $`0.999651`$ | $`0.002402`$ | $`0.759726`$ | $`-209.1288085`$ | $`-209.1287138`$ | $`4.53\times 10^{-7}`$ |
| $`10^{-4}`$ | $`0.997091`$ | $`0.007501`$ | $`0.750137`$ | $`-67.6834207`$ | $`-67.6834257`$ | $`7.30\times 10^{-8}`$ |
| $`10^{-3}`$ | $`0.977725`$ | $`0.022481`$ | $`0.710907`$ | $`-23.3354545`$ | $`-23.3354435`$ | $`4.70\times 10^{-7}`$ |
| $`10^{-2}`$ | $`0.871105`$ | $`0.055693`$ | $`0.556933`$ | $`-10.3120158`$ | $`-10.3120156`$ | $`1.43\times 10^{-8}`$ |
| $`5\times 10^{-2}`$ | $`0.687897`$ | $`0.068286`$ | $`0.305386`$ | $`-9.3685948`$ | $`-9.3685958`$ | $`1.05\times 10^{-7}`$ |

Yleisen reaktiokertaluvun eksponenttilaki (16) $`\kappa_*(K) = C(\nu)K^{1 - 1/(2\nu)}`$ sekä $`4\times 4`$-Frobenius-yhtälön (17) pätevyys yleisille arvoille $`\nu \neq 1`$ varmistettiin **täydellä kaarevalla shokista satulaan -ammuntaratkaisulla** samalla aktivointienergialla $`E = 2.0`$ ($`K \in [10^{-5}, 10^{-4}]`$; äärellisen $`K`$:n $`O(K^{1/(2\nu)})`$-korjaus näkyy erityisesti arvolla $`\nu = 2`$):

| Kinetiikkaluokka ($`\nu`$, $`E=2.0`$) | Empiirinen $`\beta_K`$ ($`K=10^{-5}\text{–}10^{-4}`$) | Asymp. $`1 - \frac{1}{2\nu}`$ | $`C(\nu)`$ ($`K=10^{-5}`$) | Asymp. $`C(\nu)`$ (yht. 16) | $`4\times 4`$ yht. (17) suht. virhe |
| :--- | :---: | :---: | :---: | :---: | :---: |
| Kutistuva pallo ($`\nu = 2/3`$) | $`0.2488`$ | $`0.2500`$ | $`0.41048`$ | $`0.41071`$ | $`3.21\times 10^{-7}`$ |
| 1. kertaluvun Arrhenius ($`\nu = 1`$) | $`0.4945`$ | $`0.5000`$ | $`0.75971`$ | $`0.76346`$ | $`2.06\times 10^{-7}`$ |
| Bimolekulaarinen $`^{12}\text{C}+{}^{12}\text{C}`$ ($`\nu = 2`$) | $`0.7255`$ | $`0.7500`$ | $`1.56067`$ | $`1.63874`$ | $`3.53\times 10^{-6}`$ |

### 4.4 Taulukko 4: Kaksivaiheinen patologinen detonaatio — $`5\times 5`$-spektri, $`L^2`$-ylitys ja suora ODE-integrointi

Kaikki viisi tapausta ovat **globaalisti toteutuvia shokista satulaan integroituja** $`A\to B\to C`$-detonaatioita ($`q_1 = 15`$, $`k_{f,1}(T_*)=1`$, $`r_k \equiv k_{f,2}(T_*)`$):

| Regiimi | $`\gamma`$ | $`E_1/T_*,\; E_2/T_*`$ | $`r_k`$ | $`\lambda_{1,*}`$ | $`\kappa_*`$ | $`\mu_{\text{chem}}`$ | $`r_{\text{Frob}}(0)`$ | $`s_{L^2}`$ | $`s_{L^\infty}`$ | $`5\times 5`$-virhe |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| SN Ia -tyyppi ($`E_2 \gg E_1`$) | $`4/3`$ | $`1.0,\; 8.0`$ | $`0.540`$ | $`0.8834`$ | $`0.14984`$ | $`-0.10435`$ | $`-1.69643`$ | $`-0.17927`$ | $`-0.25419`$ | $`5.1\times 10^{-8}`$ |
| Tilariippumaton ($`E_1=E_2=0`$) | $`1.4`$ | $`0.0,\; 0.0`$ | $`0.379`$ | $`0.9037`$ | $`0.18144`$ | $`+0.00000`$ | $`-1.00000`$ | $`-0.09072`$ | $`-0.18144`$ | $`4.0\times 10^{-8}`$ |
| Maltillinen $`E_1`$ (alle $`L^2`$-rajan) | $`1.4`$ | $`5.0,\; 0.0`$ | $`0.346`$ | $`0.9138`$ | $`0.20634`$ | $`+0.06061`$ | $`-0.70625`$ | $`-0.04256`$ | $`-0.14573`$ | $`8.0\times 10^{-8}`$ |
| **Korkea $`E_1`$ ($`L^2`$-ylitys!)** | $`1.4`$ | $`10.0,\; 0.0`$ | $`1.034`$ | $`0.7935`$ | $`0.59867`$ | $`+0.43923`$ | **$`-0.26633`$** | **$`+0.13989`$** | $`-0.15944`$ | $`4.2\times 10^{-8}`$ |
| Jäykkä EOS (syvä $`L^2`$-ylitys) | $`5/3`$ | $`12.0,\; 0.0`$ | $`2.405`$ | $`0.4631`$ | $`2.57270`$ | $`+2.48902`$ | **$`-0.03253`$** | **$`+1.20267`$** | $`-0.08368`$ | $`1.4\times 10^{-6}`$ |

Lisäksi tapaukselle *"Korkea $`E_1`$ ($`L^2`$-ylitys)"* integroitiin **suoraan koko $`5\times 5`$-linearisoitu reaktiivinen Euler-ODE** kohti horisonttia välillä $`\xi \in [10^{-3}, 10^{-7}]`$ ja mitattiin empiirinen potenssilakikulmakerroin $`d\ln|\psi_-|/d\ln\xi`$:
- $`s = 0.00`$: empiirinen $`-0.266318`$ vs. eksakti $`-0.266326`$ (**virhe $`8.47\times 10^{-6}`$**);
- $`s = 0.20`$: empiirinen $`-0.600400`$ vs. eksakti $`-0.600401`$ (**virhe $`8.72\times 10^{-7}`$**);
- $`s = 0.50`$: empiirinen $`-1.101513`$ vs. eksakti $`-1.101512`$ (**virhe $`1.36\times 10^{-6}`$**).

**Taulukko 4B (Koostumuksesta riippuva jäätynyt äänennopeus $`b_* \neq 0`$, muuttuva $`\gamma(\lambda_1, \lambda_2)`$):** Täysi $`5\times 5`$-matriisitarkistus kaavalle (13b) $`r_{\text{Frob}}(s) = -1 - (s - \mu_{\text{chem}} + \frac{1}{2}b_*)/\kappa_*`$ vahvistaa $`b_*`$-siirtymän ja aidon satulapisteen ($`\alpha_{\text{chem}} > 0`$) $`s_{L^\infty} > 0`$ -ylityksen, kun $`b_* < 0`$ ja $`\mathcal{G}_*\alpha_{\text{chem}} + b_*\mu_{\text{chem}} < 0`$:

| Tapaus ($`\gamma(\lambda_1,\lambda_2)`$) | $`b_*`$ | $`\mu_{\text{chem}}`$ | $`\kappa_*`$ | $`\mathcal{G}_*\alpha_{\text{chem}} + b_*\mu_{\text{chem}}`$ | $`r_{\text{Frob}}(0)`$ ($`5\times 5`$) | Ennuste (13b) | Virhe | $`s_{L^\infty}`$ |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| $`b_* > 0`$ ($`\gamma`$ kasvaa) | $`+0.0390`$ | $`+0.6445`$ | $`0.7899`$ | $`+0.2604`$ | $`-0.208718`$ | $`-0.208718`$ | $`3.7\times 10^{-9}`$ | $`-0.1649`$ |
| $`b_* < 0`$ ($`s_{L^\infty} < 0`$ yhä) | $`-0.0333`$ | $`+0.5583`$ | $`0.8488`$ | $`+0.4647`$ | $`-0.322544`$ | $`-0.322544`$ | $`4.1\times 10^{-8}`$ | $`-0.2738`$ |
| **$`b_* < 0`$ ($`s_{L^\infty} > 0`$ ylitys!)** | **$`-0.1297`$** | $`+2.2789`$ | $`2.3145`$ | **$`-0.1354`$** | **$`+0.012637`$** | $`+0.012639`$ | $`2.4\times 10^{-6}`$ | **$`+0.0293`$** |

---

## 5. Kirjallisuuskartoitus ja rehellinen uutuusarvio

### (a) Vakiintunut aiempi kirjallisuus (eksaktit lähteet)
1. **ZND-, RH- ja CJ-perusta sekä patologiset detonaatiot:** Fickett & Davis (1979) esittävät yleisen tilanyhtälön ZND-yhtälöt ja patologisen ominaisarvodetonaation satulapisteen. Thompson (1971) määritteli kaasudynamiikan perusderivaatan $`\mathcal{G}`$.
2. **Lineaarinen detonaatiostabiliteetti, kaarevuus ja $`\nu = 1/2`$-malli:** Erpenbeck (1962) ja Lee & Stewart (1990) muotoilivat 1D-ZND-normaalimoodistabiliteetin. Stewart & Bdzil (1988) kehittivät kaarevien detonaatioiden DSD-teorian, ja Kasimov & Stewart (2004) tutkivat sisäisen äänipinnan roolia kausaalisena rajana. Sharpe (1999a) mallinsi tyypin Ia supernovien patologiset C–O-detonaatiot ($`\rho_0 \ge 2\times 10^7\text{ g cm}^{-3}`$), ja Sharpe (1999b) suoritti patologisten detonaatioiden lineaarisen stabiliteettianalyysin käyttämällä paikallista Frobenius-kehitelmää säännöllisen äänierikoispisteen ympärillä säännöllisyysreunaehdon asettamiseen ja eristettyjen stabiilien (vaimenevien) moodien laskemiseen. Watt & Sharpe (2004) sovelsivat vastaavaa paikallista Frobenius-analyysiä kaarevien detonaatioiden lineaariseen stabiliteettiin, ja Short ym. (2008) analysoivat tiiviin aineen $`\nu = 1/2`$-mallin stabiliteetin hyödyntäen sen äärellistä reaktiovyöhykettä ja säännöllistä äänipistettä.
3. **Analoginen gravitaatio ja horisonttisäännöllisyys:** Unruh (1981), Visser (1998) ja Barceló, Liberati & Visser (2011) osoittivat akustisten häiriöiden noudattavan kaarevaa akustista metriikkaa pintagravitaatiolla $`\kappa_H`$. Liberati, Sonego & Visser (2000) todistivat, että kitkattoman stationaarisen virtauksen äänikurkussa $`\kappa_H`$ divergoi yleisesti ilman hienosäädettyä yhteensopivuusehtoa. Aretakis (2015) osoitti ekstremaalisten ($`\kappa = 0`$) horisonttien hitaan algebrallisen vaimenemisen ja derivaattaepästabiliteetin, ja Cardoso ym. (2018) todistivat, että lähes ekstremaalisissa RN–dS-mustissa aukoissa vaimenevien skalaarihäiriöiden $`H^1_{\text{loc}}`$-säännöllisyys ($`\partial_u\phi \sim u^{\beta-1} \in L^2`$) Cauchy-horisontilla määräytyy kynnyksestä $`\beta = |\mathrm{Im}\,\omega|/\kappa_- = 1/2`$.
4. **Tiiviin aineen hiilikondensaatio:** Shaw & Johnson (1987) mallinsivat detonaation hiiliklusterointia diffuusiorajoitteisena, käytännössä aktivointienergiattomana Smoluchowski-koagulaationa, ja Hammons ym. (2021) mittasivat synkrotroni-TR-SAXS:lla nanotimanttien aggregoitumisen $`\lesssim 0.1\,\mu\text{s}`$ aikaskaalassa.

### (b) Mikä tässä havainnossa on aidosti uutta (ja mikä on episteeminen raja)?
- **Aito uusi teoreettinen synteesi ja eksaktit lauseet:** Kirjallisuudessa ei ole aiemmin yhdistetty näitä neljää traditiota yhdeksi kvantitatiiviseksi kehykseksi, joka:
  1. Todistaa yleisen tilanyhtälön neliöjuurilain kautta, että **jokainen $`\nu > 1/2`$ täydellisen reaktion CJ-detonaatio on ekstremaalinen akustinen horisontti ($`\kappa_{\text{CJ}} = 0`$)** (mukaan lukien äärellisen paksuuden raepalamisikkuna $`1/2 < \nu < 1`$), että $`\nu_c = 1/2`$ on täsmällinen **kausaalieristyksen ($`\tau_{\text{ac}} < \infty`$ vs. $`\infty`$) ja spektriluokan (Fuchs vs. epäsäännöllinen) faasitransitio**, ja että $`\nu < 1/2`$-mallit toteuttavat Liberati–Sonego–Visserin divergoivan $`\kappa_H = \infty`$ -ilmiön Peanon epäyksikäsitteisyyden kautta.
  2. Johtaa suljetun muodon **yleisen kaarevuuden ekstremaalisuuden rikkoutumislain** $`\kappa_*(K) \propto K^{1 - 1/(2\nu)}`$ (yhtälö 16) ja täyden $`4\times 4`$- / $`5\times 5`$-Euler-Frobenius-eksponentin $`r_{\text{Frob}}(s) = -1 - (s-\mu+\frac{1}{2}b_*)/\kappa_*`$ (yhtälöt 9, 13, 13b, 17).
  3. Yhdistää **Sharpen (1999b)**, **Watt & Sharpen (2004)** ja **Short ym. (2008)** aiemmin erikseen tutkitut paikalliset Frobenius-säännöllisyysrakenteet yhdeksi akustisen pintagravitaation $`\kappa_*`$ ja spontaanin ekstremaalisuuden rikkoutumisen spektrirakoteoriaksi, selittäen yleisesti miksi eristettyjä vaimenevia moodeja esiintyy täsmälleen $`\kappa_* > 0`$ -tapauksissa.
  4. Todistaa yleisen algebrallisen rajan **$`\kappa_* > \mu_{\text{chem}}`$** (joka takaa $`s_{L^\infty} < 0`$ ehdoitta kun $`b_* = 0`$, yhtälö 14, kun taas $`b_* < 0`$ voi ylittää $`s_{L^\infty} > 0`$ ehdolla $`|b_*|\mu_{\text{chem}} > \mathcal{G}_*\alpha_{\text{chem}}`$, yhtälö 13b) sekä paljastaa **$`L^2`$-säännöllisyysylityksen** $`\mu_{\text{chem}} > \frac{1}{2}\sqrt{\mathcal{G}_*\alpha_{\text{chem}}}`$ (yhtälö 15) täsmällisenä matemaattisena potenssilaki-$`L^2`$-integroituvuusanalogiana Cardoso ym. (2018) $`H^1_{\text{loc}}`$-kynnykselle $`\beta = 1/2`$ (eri PDE, sama horisontin eksponenttikynnys).
- **Episteeminen rajaus:** Tässä *ei* väitetä, että kvanttimekaaninen Hawking-säteily ($`T_H = \hbar\kappa_*/(2\pi k_B) \sim 10^{-6}\text{–}10^{-2}\text{ K}`$) olisi kokeellisesti havaittavissa makroskooppisessa räjähteessä tai supernovassa. Akustinen pintagravitaatio $`\kappa_*`$ on tässä työssä täysin **klassinen kaasudynamiikan ja PDE-spektriteorian suure** (karakteristikkojen Lyapunov-irtautumisnopeus ja Frobenius-spektriraon leveys). Lisäksi kaavat (3)–(17) on todistettu 1D-/kvasi-1D-kitkattomalle reaktiiviselle Euler-mallille; viskositeetti, diffuusio ja 3D-solurakenne modifioivat horisontin hienorakennetta.

---

## 6. Konkreettiset, falsifioitavat ennusteet kolmella fysiikan alalla

Ohjelman `verify_novel_observation.py` tarkistus 5 laskee kaavoista (11)–(16) konkreettiset dimensioitetut suureet:

1. **Astrofysiikka — tyypin Ia supernovien 1D/3D-reaktiivinen hydrodynamiikka (C–O-valkoiset kääpiöt):**
   - Sharpen (1999a) mukaan C–O-detonaatio muuttuu tavallisesta CJ-detonaatiosta patologiseksi (endoterminen pii-poltto / fotodisintegraatio) alkutiheydellä $`\rho_0 \gtrsim 2\times 10^7\text{ g cm}^{-3}`$.
   - **Falsifioitava ennuste:** Suora 1D-lineaarinen normaalimoodistabiliteetti- tai impulssivastesimulaatio yli tiheyskynnyksen $`\rho_0 \approx 2\times 10^7\text{ g cm}^{-3}`$ ennustaa **epäjatkuvan spektrisiirtymän**: tiheysrajan alapuolella ($`\nu = 2`$ bimolekulaarinen hiilifuusio, $`\kappa_{\text{CJ}} = 0`$) takapäästä lähetetyn heikon $`C_-`$-häiriön vaimeneminen on algebrallista ilman diskreettejä vaimenevia moodeja; rajan yläpuolella ($`E_2 > E_1 \implies \mu_{\text{chem}} < 0`$) avautuu leveä vaimenevien diskreettien moodien kaista $`-\kappa_* - |\mu_{\text{chem}}| < \mathrm{Re}(s) < 0`$. Suuruusluokan dimensioskaalausarviolla $`\kappa_* \sim 0.2\,c_*/\ell_*`$ tyypillisillä patologisen vyöhykkeen skaaloilla $`\ell_* \sim 0.1\text{–}10\text{ cm}`$ ($`c_* \approx 7.5\times 10^6\text{ m/s}`$) akustinen pintagravitaatio asettuu suuruusluokkaan $`\kappa_* \sim 1.5\times 10^7\text{–}1.5\times 10^9\text{ s}^{-1}`$ (irtautumisaika $`\kappa_*^{-1} \sim 0.7\text{–}67\text{ ns}`$).
2. **Tiiviin aineen räjähteet ja detonaationanotimanttien (DND) synteesi (PDV-interferometria ja synkrotroni-TR-SAXS):**
   - Sylinterimäisissä räjähdepanoskokeissa (*rate stick*, esim. Composition B, $`D_{\text{CJ}} \approx 7.98\text{ km/s}`$, $`c_{\text{CJ}} \approx 5.88\text{ km/s}`$, $`k_{\text{CJ}} \sim 10^7\text{ s}^{-1}`$, $`\mathcal{G}_{\text{CJ}} \approx 1.9`$, $`\sigma_{\text{CJ}} \approx 0.14`$) rintaman kaarevuus $`K \propto 1/R`$ vaihtelee tyypillisesti välillä $`K = 5\text{–}50\text{ m}^{-1}`$.
   - **Falsifioitava ennuste (kinetiikan kertaluvun suora mittari):** Yhtälön (16) mukaan lähellä äänipintaa mitatun hiukkasnopeusgradientin $`\kappa_*(K)`$ riippuvuus panoksen halkaisijasta määrää suoraan reaktion loppuvaiheen kertaluvun $`\nu`$ eksponentista $`\beta_K = 1 - \frac{1}{2\nu}`$:
     - Kutistuvan pallon raepalamiselle ($`\nu = 2/3`$): $`\kappa_* \propto K^{1/4}`$ ($`\kappa_* \approx 8.8\times 10^5\text{–}1.6\times 10^6\text{ s}^{-1}`$, $`\kappa_*^{-1} \approx 0.64\text{–}1.14\,\mu\text{s}`$).
     - Ensimmäisen kertaluvun bulkkikinetiikalle ($`\nu = 1`$): $`\kappa_* \propto K^{1/2}`$ ($`\kappa_* \approx 3.2\times 10^5\text{–}1.0\times 10^6\text{ s}^{-1}`$, $`\kappa_*^{-1} \approx 1.0\text{–}3.2\,\mu\text{s}`$).
     Tämä eksponenttiero ($`K^{1/4}`$ vs. $`K^{1/2}`$) on suoraan falsifioitavissa fotonisella Doppler-velosimetrialla (PDV) yhdistettynä APS/ESRF-synkrotronien aikaresolvoituun TR-SAXS-mittaukseen (Hammons ym. 2021), jossa voidaan lisäksi testata, siirtääkö matalan aktivointienergian ($`E_2 \approx 0`$) hiilikondensaatio $`E_1 > E_2`$ -reaktion kohti $`L^2`$-ylityskynnystä (15).
3. **Pyörivät detonaatiomoottorit (RDE) ja laskennallisen detonaatiofysiikan verifiointitestit:**
   - **Numeerinen kausaalieristyskoe ($`\nu < 1/2`$ vs. $`\nu \ge 1/2`$):** 1D-reaktiivisessa Euler-ratkaisijassa pienen painepulssin sijoittaminen juuri CJ-pisteen etupuolelle ($`\xi \to 0^+`$) tavoittaa johtavan shokin äärellisessä, $`\xi`$-riippumattomassa ajassa $`\tau_{\text{ac}} < \infty`$ kaikilla $`\nu < 1/2`$ (esim. $`\nu = 0`$ ja $`\nu = 1/4`$), kun taas arvoilla $`\nu \ge 1/2`$ saapumisaika divergoi tarkasti kaavan (5) mukaisesti ($`\ln(1/\xi)`$ arvolla $`\nu=1/2`$, algebrallisesti arvoilla $`\nu > 1/2`$). Tämä osoittaa suoraan, miksi $`\nu < 1/2`$-yksinkertaistukset vuotavat numeerista takareunahäiriötä johtavaan shokkiin.
   - **RDE-rengaskanavan kaarevuus:** Rengasmaisessa $`\text{H}_2`$/ilma-RDE-kanavassa ($`K \sim 10\text{ m}^{-1}`$, $`D_{\text{CJ}} \approx 2000\text{ m/s}`$, $`c_{\text{CJ}} \approx 1100\text{ m/s}`$, $`k_{\text{CJ}} \sim 2\times 10^5\text{ s}^{-1}`$) kaarevuus tuottaa $`\kappa_* \approx 3.2\times 10^4\text{ s}^{-1}`$ ($`\kappa_*^{-1} \approx 31\,\mu\text{s}`$), joka on samaa suuruusluokkaa RDE:n akustisen kiertoajan kanssa ja ennustaa mitattavan vaimenevien diskreettien moodien kaistan korkeataajuisissa paineanturispektreissä.

---

## 7. Viiteluettelo

- **Aretakis, S.** (2015). Horizon Instability of Extremal Black Holes. *Advances in Theoretical and Mathematical Physics*, 19(3), 507–530.
- **Barceló, C., Liberati, S., & Visser, M.** (2011). Analogue Gravity. *Living Reviews in Relativity*, 14, 3.
- **Cardoso, V., Costa, J. L., Destounis, K., Hintz, P., & Jansen, A.** (2018). Quasinormal Modes and Strong Cosmic Censorship. *Physical Review Letters*, 120(3), 031103.
- **Erpenbeck, J. J.** (1962). Stability of Steady-State Equilibrium Detonations. *Physics of Fluids*, 5(5), 604–614.
- **Fickett, W., & Davis, W. C.** (1979). *Detonation*. University of California Press, Berkeley.
- **Hammons, J. A., Nielsen, M. H., Bagge-Hansen, M., Bastea, S., May, C., Shaw, W. L., Martin, A., Li, Y., Sinclair, N., Lauderbach, L. M., Hodgin, R. L., Orlikowski, D. A., Fried, L. E., & Willey, T. M.** (2021). Submicrosecond Aggregation during Detonation Synthesis of Nanodiamond. *The Journal of Physical Chemistry Letters*, 12(22), 5286–5293.
- **Kasimov, A. R., & Stewart, D. S.** (2004). On the dynamics of self-sustained one-dimensional detonations: A numerical study in the shock-attached frame. *Physics of Fluids*, 16(10), 3566–3578.
- **Lee, H. I., & Stewart, D. S.** (1990). Calculation of linear detonation instability: one-dimensional instability of plane detonation. *Journal of Fluid Mechanics*, 216, 103–132.
- **Liberati, S., Sonego, S., & Visser, M.** (2000). Unexpectedly large surface gravities for acoustic horizons? *Classical and Quantum Gravity*, 17(15), 2903–2923.
- **Sharpe, G. J.** (1999a). The structure of steady detonation waves in Type Ia supernovae: pathological detonations in C–O cores. *Monthly Notices of the Royal Astronomical Society*, 310(4), 1039–1052.
- **Sharpe, G. J.** (1999b). Linear stability of pathological detonations. *Journal of Fluid Mechanics*, 401, 311–338.
- **Shaw, M. S., & Johnson, J. D.** (1987). Carbon clustering in detonations. *Journal of Applied Physics*, 62(5), 2080–2085.
- **Short, M., Anguelova, I. I., Aslam, T. D., Bdzil, J. B., Henrick, A. K., & Sharpe, G. J.** (2008). Stability of detonations for an idealized condensed-phase model. *Journal of Fluid Mechanics*, 595, 45–82.
- **Stewart, D. S., & Bdzil, J. B.** (1988). The shock dynamics of stable multidimensional detonation. *Combustion and Flame*, 72(3), 311–323.
- **Thompson, P. A.** (1971). A fundamental derivative in gasdynamics. *The Physics of Fluids*, 14(9), 1843–1849.
- **Unruh, W. G.** (1981). Experimental Black-Hole Evaporation? *Physical Review Letters*, 46(21), 1351–1353.
- **Visser, M.** (1998). Acoustic black holes: horizons, ergospheres, and Hawking radiation. *Classical and Quantum Gravity*, 15(6), 1767–1791.
- **Watt, S. D., & Sharpe, G. J.** (2004). One-dimensional linear stability of curved detonations. *Proceedings of the Royal Society of London. Series A*, 460(2049), 2551–2568.
