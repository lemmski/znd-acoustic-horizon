# Detonaatiofysiikan tieteelliset tutkimussovellukset: astrofysiikasta materiaalitieteeseen ja ilmailupropulsioon

Zel'dovich–von Neumann–Döring (ZND) -detonaatiomalli, Rankine–Hugoniot (RH) -hyppäysehdot ja Chapman–Jouguet (CJ) -piste eivät rajoitu klassiseen kemialliseen palamistutkimukseen tai räjähdysaineisiin. Samat säilymislait, äänen nopeuteen sidotut ominaisehdot ja äärellisen reaktionopeuden relaksaatiovyöhykkeet hallitsevat fysiikkaa kymmenien suuruusluokkien yli — aina atomimittakaavan nanohiilisynteesistä ja terapascal-luokan laseriskukokeista valkoisten kääpiöiden ydinfuusioräjähdyksiin ja varhaisen maailmankaikkeuden relativistisiin tyhjiökupliin saakka.

Tässä luvussa tarkastellaan ZND-, RH- ja CJ-teorian keskeisimpiä nykyaikaisia tutkimussovelluksia kahdella pääalueella: **astrofysiikassa ja kosmologiassa** (osa 1) sekä **materiaalitieteessä ja soveltavassa teknillisessä fysiikassa** (osa 2).

---

## 1. Astrofysiikka ja kosmologia

### 1.1 Tyypin Ia supernovat: termonukleaariset detonaatiot valkoisissa kääpiöissä

Tyypin Ia supernovat (SNe Ia) ovat kosmologisten etäisyysmittausten "standardikynttilöitä" ja keskeisiä rautaryhmän alkuaineiden tuottajia. Ne syntyvät elektronidegeneroituneiden hiili–happi-valkoisten kääpiöiden (C–O WD) termonukleaarisissa räjähdyksissä. Koko ilmiön ytimessä on klassisen palamisfysiikan perustava kahtiajako **aliäänisen deflaagraation** (*deflagration*) ja **yliäänisen detonaation** (*detonation*) välillä.

#### Deflaagraatio, detonaatio ja viivästetty detonaatio (DDT)

Valkoisen kääpiön lähestyessä Chandrasekharin massarajaa ($`M_{\text{Ch}} \approx 1{,}4\,M_\odot`$) ytimen tiheys kohoaa tasolle $`\rho \sim 10^9\ \text{g cm}^{-3}`$, jolloin hiilifuusio syttyy epävakaasti. Historiallisesti havaittiin pian, ettei kumpikaan puhdas palamismuoto yksinään selitä havaittuja Tyypin Ia supernovia:
- **Puhdas detonaatio** korkeassa ytimen tiheydessä polttaa lähes koko tähden täydellisesti ydintilastolliseen tasapainoon (*nuclear statistical equilibrium*, NSE, pääasiassa $`^{56}\text{Ni}`$), jolloin spektreissä havaittavat keskiraskaat alkuaineet (*intermediate-mass elements*, IME: Si, S, Ca) jäävät puuttumaan (Khokhlov 1991).
- **Puhdas 3D-deflaagraatio** puolestaan etenee liian hitaasti; Gamezo, Khokhlov ja Oran (2005) osoittivat kolmiulotteisilla reaktiivisen virtausdynamiikan simulaatioilla, että puhdas deflaagraatio tuottaa liian alhaisen kineettisen energian ($`\sim 0{,}6 \times 10^{51}\ \text{erg}`$) ja jättää epäfysikaalisesti palamatonta hiiltä ja happea räjähdyksen keskusalueille.

Ratkaisuksi Khokhlov (1991) esitti **viivästetyn detonaation mallin** (*delayed detonation* / *Deflagration-to-Detonation Transition*, DDT):
1. Räjähdys alkaa ytimessä aliäänisenä turbulenttisena deflaagraationa, jota kiihdyttävät noste ja Rayleigh–Taylor-epävakaudet.
2. Deflaagraatio esilaajentaa valkoista kääpiötä ja laskee sen ulkokerrosten tiheyttä.
3. Kun turbulentti liekki saavuttaa kriittisen siirtymätiheyden ($`\rho_{\text{tr}} \sim 10^7\ \text{g cm}^{-3}`$), tapahtuu DDT-siirtymä, joka laukaisee yliäänisen detonaatioaallon läpi esilaajentuneen tähden.

Gamezo, Khokhlov ja Oran (2005) vahvistivat 3D-simulaatioissaan, että DDT-malli polttaa ytimen tehokkaasti, vapauttaa havaittuja räjähdyksiä vastaavan kokonaisenergian $`(1{,}3\text{–}1{,}6) \times 10^{51}\ \text{erg}`$ ja tuottaa sekä oikean $`^{56}\text{Ni}`$-määrän että keskiraskaiden alkuaineiden kerrostuneen jakautuman. Seitenzahl ym. (2013) laajensivat tämän järjestelmälliseksi 3D-viivästetyn detonaation mallisarjaksi yksityiskohtaisella nukleosynteesillä osoittaen, kuinka syttymispisteiden lukumäärä ja esilaajenemisen aste säätelevät supernovan kirkkautta.

#### Alichandrasekharilainen kaksoisdetonaatio (*sub-Chandrasekhar double-detonation*)

Viime vuosikymmenen keskeinen läpimurto SNe Ia -tutkimuksessa on ollut **alichandrasekharilaisen kaksoisdetonaation** (*double-detonation*) nousu johtavaksi vaihtoehtoiseksi räjähdyskanavaksi. Siinä Chandrasekharin massaa kevyempi C–O-valkoinen kääpiö ($`\sim 0{,}8\text{–}1{,}1\,M_\odot`$) on kerännyt pinnalleen ohuen heliumkuoren. Heliumkuoressa syttyvä sivuttainen detonaatio lähettää sisäänpäin kääntyvän ja konvergoivan shokkiaallon, joka tiivistää ja kuumentaa C–O-ytimen sytyttäen toisen, tähden täydellisesti hajottavan ydindetonaation.

- **Shen, Kasen, Miles ja Townsley (2018)** tarkastelivat dynaamisesti ohjattua kahden degeneroituneen tähden kaksoisdetonaatiomallia (*dynamically-driven double-degenerate double-detonation*, D6) ja laskivat paljaiden alichandrasekharilaisten C–O-valkoisten kääpiöiden detonaatioita. He osoittivat, että keskimääräisen kirkkauden normaali Tyypin Ia supernova selittyy hyvin noin $`\sim 1{,}0\,M_\odot`$ C–O-valkoisen kääpiön detonaatiolla ilman Chandrasekharin massarajan saavuttamista.
- **Polin, Nugent ja Kasen (2019)** suorittivat laajan parametrikartoituksen ydinmassoille $`0{,}6\text{–}1{,}2\,M_\odot`$ ja heliumkuorimassoille $`0{,}01`$, $`0{,}05`$ ja $`0{,}08\,M_\odot`$. He osoittivat, että paksut heliumkuoret ($`0{,}05\text{–}0{,}08\,M_\odot`$) tuottavat heliumdetonaation tuhkissa raskaita rautaryhmän alkuaineita (kuten Ti ja Cr), jotka aiheuttavat varhaisen valokäyräpiikin ja voimakkaan UV/sinisen alueen spektrivaimennuksen (*line blanketing*), kun taas ohuet heliumkuoret ($`\lesssim 0{,}01\,M_\odot`$) toistavat luonnollisesti normaalien Tyypin Ia supernovien spektrit, valokäyrät sekä Si II -laajenemisnopeuden ja huippukirkkauden korrelaation.

#### Monivaiheinen ydinpalaminen ja ZND-pituusskaalojen hierarkia

Toisin kuin yksivaiheisessa kemiallisessa detonaatiossa, C–O-plasman termonukleaarinen ZND-aalto koostuu kolmesta ajallisesti ja spatiaalisesti jyrkästi erottuvasta palamisvyöhykkeestä (Khokhlov 1989):
1. **Hiilen palaminen** ($`^{12}\text{C} + {}^{12}\text{C}`$): syttyy välittömästi johtavan shokin ja von Neumannin piikin takana halliten primaarista induktiovyöhykettä.
2. **Hapen palaminen** ($`^{16}\text{O} + {}^{16}\text{O}`$): jatkuu pidemmällä reaktiovyöhykkeellä.
3. **Piin palaminen ja relaksaatio NSE-tasapainoon**: muuntaa keskiraskaat alkuaineet rautaryhmän ytimiksi ($`^{56}\text{Ni}`$).

Näiden vaiheiden reaktioajat noudattavat jyrkkää hierarkiaa $`t_{\text{C}} \ll t_{\text{O}} \ll t_{\text{Si}}`$, mikä johtaa valtavasti toisistaan poikkeaviin ZND-pituusskaaloihin. Khokhlovin (1989) laskelmissa tiheysvälillä $`\rho_0 = 10^6\text{–}3 \times 10^9\ \text{g cm}^{-3}`$ C–O-detonaation etenemisnopeus on luokkaa $`D \approx (1{,}1\text{–}1{,}3) \times 10^9\ \text{cm s}^{-1}`$ ($`11\,000\text{–}13\,000\ \text{km s}^{-1}`$). Hiilen palamisvyöhykkeen paksuus vaihtelee tiheydestä riippuen millimetrin murto-osista senttimetreihin ja metreihin, kun taas hapen ja erityisesti piin palamisvyöhyke kasvaa tiheyden laskiessa satoihin metreihin ja kilometreihin ($`\sim 10^7\text{–}10^8\ \text{cm}`$). Kun tiheys laskee tasolle $`\rho_0 \lesssim 10^7\ \text{g cm}^{-3}`$, piin ja hapen ZND-reaktiovyöhykkeiden paksuus saavuttaa tai ylittää valkoisen kääpiön paineskaalakorkeuden ja säteen ($`\sim 10^8\ \text{cm}`$), jolloin palaminen katkeaa kesken ja tuottaa Tyypin Ia supernovien spektreissä havaittavat Si-, S- ja Ca-kerrokset (Khokhlov 1989).

Lisäksi Gamezo, Wheeler, Khokhlov ja Oran (1999) osoittivat kaksiulotteisilla simulaatioilla tiheysvälillä $`10^6\text{–}3 \times 10^7\ \text{g cm}^{-3}`$, että monivaiheinen ZND-rakenne on hydrodynaamisesti epävakaa ja muodostaa **monitasoisen solurakenteen** (*multilevel cellular structure*), jossa poikittaiset aallot ja kolmoispisteet synnyttävät pienikokoisia hiilen palamissoluja suurempien, jopa kilometriluokan piin palamissolujen sisään.

#### Elektronidegeneroitunut tilanyhtälö ja patologiset (ominaisarvo)detonaatiot

Valkoisen kääpiön sisällä painetta hallitsee relativistinen elektronidegeneraatiopaine, joka riippuu heikosti lämpötilasta. Korkean tiheyden ydinpalamisessa tapahtuu kuitenkin ilmiö, joka rikkoo klassisen tasapaino-CJ-teorian: erittäin korkeassa shokin jälkeisessä lämpötilassa osa raskaista ytimistä hajoaa **endotermisen fotodisintegraation** kautta $`\alpha`$-hiukkasiksi ja nukleoneiksi matkalla kohti NSE-tasapainoa. Tällöin nettolämmönvapautuminen ei ole monotonista vaan saavuttaa maksimin reaktiovyöhykkeen sisällä ennen lopullista tasapainotilaa.

**Sharpe (1999)** osoitti tiheysvälillä $`\rho_0 = 2 \times 10^7\text{–}10^9\ \text{g cm}^{-3}`$, että kaikki itsestään ylläpitävät C–O-detonaatiot tiheydestä $`\rho_0 \gtrsim 2 \times 10^7\ \text{g cm}^{-3}`$ ylöspäin ovat **patologisia detonaatioita** (*pathological / eigenvalue detonations*):
- Yleistetyssä ZND-mallissa termisyys $`\dot{\sigma}`$ vaihtaa etumerkkiä positiivisesta (eksoterminen fuusio) negatiiviseksi (endoterminen fotodisintegraatio/NSE-relaksaatio).
- Jotta ZND-differentiaaliyhtälön ratkaisu pysyy säännöllisenä (eikä divergoi äänipisteessä $`\eta = 1 - M^2 = 0`$), virtaus kulkee sisäisen **jäätyneen äänipisteen** (*frozen sonic point*) läpi kohdassa, jossa $`\dot{\sigma} = 0`$ ja $`M_{\text{frozen}} = 1`$ samanaikaisesti.
- Tämä satulapisteehto määrää ainutlaatuisen **ominaisarvodetonaationopeuden** $`D_* > D_{\text{CJ}}`$, ja jäätyneen äänipisteen takana virtaus kiihtyy yliääniseksi aallon koordinaatistossa kohti heikon detonaation tasapainohaaraa. Sharpe (1999) osoitti myös, että patologiset detonaatiot ovat useita kertoja paksumpia kuin vastaavat tuetut (*overdriven*) detonaatiot ja muuttavat merkittävästi rautaryhmän ja keskiraskaiden alkuaineiden suhteellista saantoa.

---

### 1.2 Tyypin I röntgenpurkaukset ja superpurkaukset akkretoivilla neutronitähdillä

Akkretoivien neutronitähtien pinnalle kertyy kaksoistähtikumppanilta vety- ja heliumrikasta ainetta, jonka pohjalla termonukleaarinen epävakaus laukaisee **Tyypin I röntgenpurkauksia** (*Type I X-ray bursts*, kesto $`\sim 10\text{–}100\ \text{s}`$) sekä syvemmällä hiilipitoisessa kuoressa huomattavasti harvinaisempia ja energisempiä **superpurkauksia** (*superbursts*, kesto useita tunteja). Molemmissa tapauksissa palamisrintaman dynamiikkaa hallitsee deflaagraation ja detonaation välinen raja.

- **Sivuttainen heliumdeflaagraatio ja Coriolis-voima**: Tavallisissa Tyypin I röntgenpurkauksissa palaminen etenee tyypillisesti aliäänisenä deflaagraatioliekkinä neutronitähden pinnan suuntaisesti. **Spitkovsky, Levin ja Ushomirsky (2002)** osoittivat, että nopeasti pyörivillä neutronitähdillä ($`f_{\text{spin}} \sim 300\text{–}600\ \text{Hz}`$) Coriolis-voima rajoittaa kuuman palaneen kaasun sivuttaista leviämistä geostrofisella tasapainolla ("termonukleaariset hurrikaanit"), mikä määrää liekin etenemisnopeuden ja selittää havaitut purkausoskillaatiot. **Cavecchi ym. (2013)** varmensivat moniulotteisilla hydrodynaamisilla simulaatioilla, kuinka pyörimisnopeus, kitka ja barokliiniset virtaukset säätelevät liekkirintaman leveyttä ja nopeutta neutronitähden pinnalla.
- **Heliumdetonaatiot paksussa kuoressa**: Riittävän paksussa ja degeneroituneessa heliumkerroksessa paikallinen syttyminen voi ylittää deflaagraatiorajan ja edetä sivuttaisena detonaationa. **Fryxell ja Woosley (1982a, 1982b)** esittivät varhaisimmat kaksiulotteiset simulaatiot neutronitähden pinnan termonukleaarisista detonaatioista, ja **Zingale ym. (2001)** mallinsivat FLASH-koodilla 2D-sylinterisymmetrisiä heliumdetonaatioita osoittaen, kuinka sivuttainen detonaatio nostaa kuuman kaasun hydrostaattisen kerroksen yläpuolelle ja synnyttää voimakkaita shokki- ja harvenemisaaltoja.
- **Hiilidetonaatio neutronitähtien superpurkauksissa**: **Weinberg ja Bildsten (2007)** mallinsivat hiilirikkaiden superpurkausten syttymisen syvällä akkretoivan neutronitähden meressä/kuoressa pylvästiheydellä $`y_{\text{ign}} \sim 10^{12}\ \text{g cm}^{-2}`$. Epävakaa hiilifuusio käynnistää ylöspäin etenevän **hiilidetonaatioaallon**, joka kiihtyy tiheysgradienttia pitkin kohti pintaa. Kun aalto saavuttaa kriittisen pylvästiheyden $`y_{\text{det}} \approx 2 \times 10^{11}\ \text{g cm}^{-2}`$, hiilen palamisaikaskaala ylittää paikallisen dynaamisen aikaskaalan: detonaatio sammuu, ja sen johtava shokkiaalto irtaantuu palamisrintamasta. Tämä pintaa kohti jyrkkenevä shokkiaalto sytyttää ulomman akkretoidun heliumkerroksen epävakaaseen $`^{4}\text{He}`$-palamiseen, mikä tarjoaa suoran hydrodynaamisen selityksen superpurkausten alussa havaituille lyhyille esipurkauksille (*precursor bursts*, mm. lähteissä 4U 1820–30 ja 4U 1636–54).

---

### 1.3 Kosmologiset ensimmäisen kertaluvun faasimuutokset: relativistiset detonaatiot ja gravitaatioaallot

Yksi 2000-luvun vaikuttavimmista ZND/RH/CJ-teorian yleistyksistä löytyy varhaisen maailmankaikkeuden kosmologiasta. Jos sähköheikko faasimuutos (*electroweak phase transition*, EWPT) — tai jokin Standardimallin laajennuksen ennustama kosmologinen faasimuutos — on **ensimmäisen kertaluvun faasimuutos**, se etenee nukleoitumalla uuden (todellisen tyhjiön) faasin kuplina vanhan (metastabiilin) faasin ja kuuman relativistisen säteilyplasman keskellä.

**Steinhardt (1982)** osoitti uraauurtavassa työssään, että laajenevan tyhjiökuplan seinämä ja siihen kytkeytynyt kosminen plasma noudattavat tarkasti **relativistisia Rankine–Hugoniot-hyppäysehtoja**, joissa latentti tyhjiöenergia $`\Delta V`$ (parametrisoitu faasimuutoksen voimakkuusparametrilla $`\alpha`$, eli tyhjiöenergian ja säteilyenergiatiheyden suhteella) vastaa palamisfysiikan kemiallista vapautumisenergiaa $`q`$. **Espinosa, Konstandin, No ja Servant (2010)** johtivat täydellisen relativistisen hydrodynaamisen energiataseen ja luokittelivat kuplaseinämän nopeuden $`v_w`$ perusteella kolmeen tarkkaan moodiin (pussimallin tilanyhtälössä relativistinen äänen nopeus on $`c_s = 1/\sqrt{3} \approx 0{,}577c`$):

1. **Relativistinen deflaagraatio** ($`v_w < c_s`$): seinämä liikkuu aliäänisesti; sen edellä kulkee kompressioshokkirintama, joka lämmittää ja kiihdyttää plasmaa seinämän edellä, kun taas seinämän takana plasma on levossa.
2. **Hybridi eli yliääninen deflaagraatio** ($`c_s < v_w < v_J`$): seinämän edellä kulkee edelleen edeltävä shokkiaalto, mutta seinämän takana virtaus saavuttaa äänen nopeuden ($`v_- = c_s`$, Jouguet-ehto) ja liittyy harvenemisaaltoon (*rarefaction wave*).
3. **Relativistinen detonaatio** ($`v_w \ge v_J`$): seinämä liikkuu yliäänisesti suoraan häiriintymättömään plasmaan ilman edeltävää shokkia, ja sen perässä seuraa harvenemisaalto. Rajatapaus $`v_w = v_J`$ on **Chapman–Jouguet-detonaatio**, jonka nopeus pussimallissa määräytyy tarkasti faasimuutoksen voimakkuudesta $`\alpha`$:

   $`\displaystyle v_J(\alpha) = \frac{\sqrt{\frac{1}{3}} + \sqrt{\frac{2}{3}\alpha + \alpha^2}}{1 + \alpha} = \frac{1 + \sqrt{3\alpha^2 + 2\alpha}}{\sqrt{3}(1 + \alpha)}.`$

   Kun $`\alpha \to 0`$, $`v_J \to c_s = 1/\sqrt{3}`$, ja kun $`\alpha \to \infty`$, $`v_J \to 1`$ (valonnopeus $`c = 1`$).

Tämä hydrodynaaminen luokittelu määrittää suoraan kaksi modernin fysiikan keskeisintä havaittavaa ilmiötä:
- **Gravitaatioaaltospektri LISA-observatoriolle**: Kuplien laajetessa ja törmätessä plasmaan siirtyvä liike-energia osuudella $`\kappa_v(\alpha, v_w)`$ synnyttää pitkäikäisiä akustisia ääniaaltoja ja magnetohydrodynaamista turbulenssia, jotka säteilevät stokastisen gravitaatioaaltotaustan millihertsien taajuusalueella. **Caprini ym. (2020, LISA Cosmology Working Group)** osoittivat, että ääniaaltolähde hallitsee signaalia ja että tehokkuuskerroin $`\kappa_v`$ saavuttaa huippunsa lähellä Jouguet-pistettä $`v_w \approx v_J`$ (hybridi-/Jouguet-rajalla), mikä vaikuttaa suoraan tulevan avaruusinterferometri LISA:n (*Laser Interferometer Space Antenna*) havaintokykyyn.
- **Sähköheikko baryogeneesi (EWBG)**: Maailmankaikkeuden aine–antiaine-epäsymmetrian synty EWPT:ssä edellyttää CP-rikkovien kiraalisten virtojen diffuusiota kuplaseinämän eteen symmetriseen faasiin, missä sfaleroniprosessit muuntavat ne baryoniluvuksi. Perinteisen käsityksen mukaan tämä vaati aliäänisen deflaagraation ($`v_w < c_s`$), mikä loi jännitteen vahvojen (nopeaseinämäisten) LISA-gravitaatioaaltosignaalien ja baryogeneesin välille. **Cline ja Kainulainen (2020)** osoittivat kuitenkin tarkemmalla kineettisellä kuljetusteorialla, ettei hiukkasdiffuusio sammu äkillisesti äänen nopeudessa $`v_w = c_s`$, vaan käyttäytyy sileästi yli $`c_s`$:n pitäen sähköheikon baryogeneesin elinkelpoisena myös yliäänisillä hybridi- ja detonaatioseinämillä — yhdistäen näin relativistisen detonaatiohydrodynamiikan suoraan hiukkasfysiikan alkuperäkysymyksiin.

---

## 2. Materiaalitiede ja soveltava teknillinen fysiikka

### 2.1 Detonaationanotimanttien (DND) synteesi ja reaaliaikainen röntgendiagnostiikka

Yksi suorimmista materiaalitieteellisistä sovelluksista ZND-rakenteelle ja CJ-tilalle on **detonaationanotimanttien** (*detonation nanodiamonds*, DND) teollinen ja tieteellinen synteesi. Kun vahvasti negatiivisen happitasapainon räjähdysaineita — klassisesti RDX:n ja TNT:n seoksia kuten **Composition B** (60 % RDX / 40 % TNT) tai 50/50 TNT/RDX-seoksia — detonoidaan suljetussa kammiossa ilman ulkopuolista happea, räjähdemolekyylien ylimääräinen hiili ei hapetu täydellisesti kaasuiksi ($`\text{CO}_2, \text{CO}`$), vaan kondensoituu kiinteiksi hiilinanohiukkasiksi (Greiner ym. 1988; Danilenko 2004; Mochalin ym. 2012).

#### Termodynamiikka ja reaktiovyöhykkeen kinetiikka

Standarditiheyksisen Composition B:n ($`\rho_0 \approx 1{,}71\text{–}1{,}72\ \text{g cm}^{-3}`$) detonaatiossa tyypillinen detonaationopeus on $`D_{\text{CJ}} \approx 7{,}9\text{–}8{,}0\ \text{km s}^{-1}`$ (referenssiarvo $`\approx 7{,}98\ \text{km s}^{-1}`$), CJ-paine $`P_{\text{CJ}} \approx 29\text{–}29{,}5\ \text{GPa}`$ ja lämpötila $`T_{\text{CJ}} \approx 3000\text{–}4000\ \text{K}`$ (yleisemmin DND-synteesissä käytetyillä TNT/RDX-seoksilla, kuten 50/50-seoksilla ja eri pakkaustiheyksillä, $`P_{\text{CJ}} \sim 20\text{–}30\ \text{GPa}`$, $`T_{\text{CJ}} \sim 3000\text{–}4000\ \text{K}`$; Mochalin ym. 2012). Nämä ZND-reaktiovyöhykkeen ja CJ-tason olosuhteet osuvat suoraan hiilen faasidiagrammissa **timantin termodynaamiseen stabiilisuusalueeseen** (lähelle nestemäisen hiilen ja timantin rajaa):
- **Nukleaatio ja kasvu**: Vapaat hiiliatomit ja pienet klusterit kondensoituvat nanosekuntien ja satojen nanosekuntien aikana ZND-reaktiovyöhykkeessä ja välittömästi CJ-tason tuntumassa muodostaen erittäin tasakokoisia, primaariselta kidekooltaan **$`4\text{–}5\ \text{nm}`$** $`sp^3`$-timanttikiteitä (Mochalin ym. 2012).
- **Kineettinen jäädyttäminen Taylor-harvenemisaallossa**: Pelkkä syntyminen CJ-tasossa ei riitä; jotta metastabiilit nanotimantit eivät muutu grafiitiksi (grafitisoidu) paineen laskiessa lämpötilan pysyessä korkeana, räjähdyskaasujen on jäähdyttävä erittäin nopeasti perässä seuraavassa adiabaattisessa **Taylor-harvenemisaallossa** ja kammion jäähdytysväliaineessa (esim. vesi/jää "märkäsynteesissä" tai inertti $`\text{CO}_2/\text{N}_2`$-kaasu "kuivasynteesissä"). Näin termodynaaminen reitti leikkaa timantti–grafiitti-faasirajan riittävän alhaisessa lämpötilassa, jossa $`sp^3 \to sp^2`$ -muutos on kineettisesti estynyt.

#### Aikaerotteinen synkrotroni-SAXS/XRD-tutkimus

Viimeisen vuosikymmenen aikana synkrotronilähteiden (erityisesti Argonne National Laboratoryn *Advanced Photon Source*, APS, ja sen *Dynamic Compression Sector*, DCS) aikaerotteinen pienkulmaröntgensironta (**TR-SAXS**) ja röntgendiffraktio (**XRD**) ovat mahdollistaneet hiilen kondensaation suoran mittaamisen *in situ* elävän detonaatioaallon takana nanosekuntien aikaresoluutiolla:
- **Bagge-Hansen ym. (2015)** osoittivat TR-SAXS-menetelmän tehon detonoivassa heksanitrostilbeenissä (HNS) mittaamalla, että hiilikondensaatit muodostuvat erittäin nopeasti ($`\lesssim 0{,}41\ \mu\text{s}`$ detonaatiorintaman ohituksen jälkeen) hiukkasiksi, joiden hitaussäde $`R_g \approx 2{,}7\ \text{nm}`$ säilyy vakiona useiden mikrosekuntien ajan.
- **Firestone ym. (2017)** sovelsivat TR-SAXS-mittauksia APS:n DCS-sädelinjalla detonoivaan Composition B:hen kartoittaen fraktaalisten, monikerroksisten hiilikondensaattien varhaista muodostumista suoraan kemiallisen reaktiovyöhykkeen sisällä.
- **Watkins ym. (2017)** seurasivat TR-SAXS:lla TATB-pohjaisen PBX 9502 -räjähteen hiiliklustereiden kasvua $`0{,}1\text{–}2{,}0\ \mu\text{s}`$ detonaatiorintaman takana osoittaen, että hiilinanohiukkaset saavuttavat maksimikokonsa jo noin $`\sim 200\ \text{ns}`$ kuluessa ja että lopullinen koostumus on järjestäytyneen (timanttimaisen) ja järjestäytymättömän hiilen seos.
- **Bagge-Hansen ym. (2019)** paljastivat ultranopeilla röntgenmittauksilla, että kun detonaation termodynaaminen rata kulkee korkean lämpötilan nestemäisen hiilen alueen kautta timantin stabiilisuusalueen sijaan, hiili kondensoituu nestemäisten pisaroiden kautta **hiilinanosipuleiksi** (*carbon nano-onions*).
- **Hammons ym. (2021)** osoittivat TR-SAXS-mittauksilla, että detonaationanotimanttien aggregoituminen pienen fraktaaliulottuvuuden rakenteiksi alkaa jo **$`0{,}1\ \mu\text{s}`$** detonaatiorintaman takana — siis samalla alle mikrosekunnin aikaskaalalla kuin primaaristen nanokiteiden muodostuminen itse — kun taas hiilinanosipuleita tuottavissa räjähteissä hierarkkista aggregoitumista ei havaittu ainakaan $`\ge 10\ \mu\text{s}`$ aikana.

---

### 2.2 Shokki-indusoitu kiinteän olomuodon synteesi ja dynaamiset polymorfiset faasimuutokset

Rankine–Hugoniot- ja ZND-teorian matemaattinen rakenne toistuu hämmästyttävän täsmällisesti myös ei-räjähtävissä kiinteissä aineissa, kun voimakas shokkiaalto ajaa materiaalin **tilavuutta pienentävän polymorfisen faasimuutoksen** yli.

#### Hugoniot-käyrän taitos (*cusp*) ja moniaaltorakenne (*split shock*)

Kun kiinteä aine käy läpi tilavuusromahdukseen johtavan kiderakennemuutoksen kriittisessä paineessa $`p_{\text{tr}}`$, sen pää-Hugoniot-käyrään $`p(v)`$ syntyy terävä **taitos (*cusp*)**, jossa käyrän kulmakerroin loivenee äkillisesti ja klassinen Bethe–Weyl-konveksisuusehto $`(\partial^2 p / \partial v^2)_S > 0`$ rikkoutuu paikallisesti. Jos loppupaine $`p_2`$ ylittää siirtymäpaineen $`p_{\text{tr}}`$ mutta jää riittävän alas, ettei alkutilasta $`(v_0, p_0)`$ loppupisteeseen $`(v_2, p_2)`$ piirretty Rayleigh-suora ohita taitosta sen yläpuolelta, yksittäinen shokkiaalto on mekaanisesti epävakaa (koska toisen vaiheen aaltonopeus olisi ensimmäistä pienempi).

Seurauksena shokkiaalto jakautuu **moniaaltorakenteeksi** (*multi-wave / split shock structure*):
1. Elastinen edeltäjäaalto (*Hugoniot Elastic Limit*, HEL),
2. Ensimmäinen plastinen shokki (P1), joka puristaa materiaalin täsmälleen faasimuutostaitokseen $`(v_{\text{tr}}, p_{\text{tr}})`$, ja
3. Hitaampi faasimuutosshokki (P2), joka ajaa faasimuutoksen loppuun saakka.

Geometrisesti P1-aallon Rayleigh-suoran kulku faasimuutostaitoksen kautta — ja siirtymä takaisin yksittäiseen yliajettuun shokkiin silloin, kun Rayleigh-suora sivuaa taitosta (ylittäen P1-aallon nopeuden) — on suora matemaattinen analogia Chapman–Jouguet-sivuamisehdolle ja ZND-relaksaatiovyöhykkeelle.

Klassiset ja modernit koetulokset havainnollistavat tätä täsmällisesti:
- **Raudan $`\alpha \to \epsilon`$ -faasimuutos**: **Bancroft, Peterson ja Minshall (1956)** löysivät shokkiaaltokokeillaan raudan korkean paineen polymorfisen muutoksen tilakeskisestä kuutiollisesta ($`\alpha`$-Fe, bcc) heksagonaaliseen tiivispakkaukseen ($`\epsilon`$-Fe, hcp) paineessa $`p_{\text{tr}} \approx 13\ \text{GPa}`$ ($`0{,}13\ \text{Mbar}`$), mikä havaittiin juuri shokkiaallon jakautumisena moniaaltorakenteeksi.
- **Grafiitti–timantti-muutos**: **Erskine ja Nellis (1991)** mittasivat korkeasti orientoituneen pyrolyyttisen grafiitin (HOPG) shokkipuristuksessa nopean diffuusiottoman (martensiittisen) muuntumisen timantiksi alkamispaineessa $`19{,}6 \pm 0{,}7\ \text{GPa}`$ sekä siihen liittyvän polymorfisen kaksiaaltorakenteen. **Kraus ym. (2016)** käyttivät röntgenvapaan elektronilaserin (XFEL) ultranopeaa *in situ* -röntgendiffraktiota shokkipaineilla $`19\text{–}228\ \text{GPa}`$ osoittaen, että sekä pyrolyyttisessä että polykiteisessä grafiitissa kuutiollinen timantti muodostuu nanosekuntien aikaskaalalla noin $`50\ \text{GPa}`$:sta alkaen, kun taas heksagonaalinen timantti (**lonsdaleiitti**) syntyy suoraan yksinomaan pyrolyyttisestä grafiitista yli $`170\ \text{GPa}`$:n shokkipaineissa — selittäen meteoriittikraattereiden luonnonlonsdaleiitin alkuperän.

#### Shokki-indusoitu kiinteän olomuodon kemia (*shock chemistry / mechanochemistry*)

Monikomponenttisissa jauheseoksissa (kuten Ni–Al- ja Ti–Al-järjestelmissä sekä keraameissa) shokkiaalto ei ainoastaan kuumenna ainetta, vaan sen voimakas plastinen leikkausmuodonmuutos, korkea venymänopeus ja kidevirheiden massatuotanto rikkovat hiukkasten pintakerrokset ja kiihdyttävät massansiirtoa moninkertaisesti. **Thadhani (1993)** vakiinnutti keskeisen käsitteellisen erottelun:
- **Shokkiavusteiset reaktiot** (*shock-assisted reactions*): shokin jälkeisessä jäännöslämpötilassa tapahtuva synteesi, jota shokin tuottamat kidevirheet ja tiivistyminen kiihdyttävät.
- **Shokki-indusoidut reaktiot** (*shock-induced reactions*): kemialliset reaktiot, jotka etenevät suoraan korkeapaineisen shokkiaallon nousu- ja kestoaikana ($`< 1\ \mu\text{s}`$) muodostaen kiinteän olomuodon reaktiivisen aallon, jota voidaan kuvata ZND-tyyppisellä shokki–reaktio-kytkennällä.

---

### 2.3 Räjähdyshitsaus ja korkean paineen tilanyhtälömittaukset Hugoniot-kokeilla

#### Räjähdyshitsaus ja -pinnoitus (*explosive welding / cladding*)

Räjähdyshitsaus (EXW) hyödyntää hallittua, matalan tai keskitason detonaationopeuden räjähdysainetta kiihdyttämään lentolevyn (*flyer plate*) vinossa kulmassa kiinteää pohjalevyä (*base plate*) vasten. **Cowan ja Holtzman (1963)** johtivat klassisessa hydrodynaamisessa analyysissään ehdot, joiden vallitessa törmäyspisteen etenemisnopeus on aliääninen metallien tilavuusäänennopeuteen nähden:
- Riittävän suuren dynaamisen paineen alla metallit käyttäytyvät törmäysvyöhykkeessä lähes viskositeetittoman nesteen tavoin, ja törmäyspisteestä purkautuu eteenpäin erittäin nopea metallinen **suihku (*jet*)**, joka kuorii ja poistaa pintojen oksidikerrokset ja epäpuhtaudet.
- Puhtaat atomitasot puristuvat yhteen kiinteän olomuodon metallurgiseksi liitokseksi ilman massiivista sulamista, jolloin toisilleen hitsauskelvottomat metalliparit (kuten titaani–teräs, alumiini–teräs tai kupari–teräs) voidaan liittää lujasti yhteen.
- Törmäysrajapintaan syntyy tyypillinen aaltomainen geometria, jota **Bataev ym. (2019)** ovat mallintaneet yhdistämällä kokeellisen mikroskopian ja hiukkaspohjaiset hydrodynaamiset simulaatiot (SPH), selvittäen äärimmäisen korkean venymänopeuden paikallisen leikkauksen, pyörrevirtaukset ja metastabiilit rajapintafaasit.

#### Korkean paineen tilanyhtälömittaukset (EOS) Hugoniot-kokeilla

Rankine–Hugoniot-säilymisyhtälöt tarjoavat suoran, mallista riippumattoman tavan mitata aineen **tilanyhtälöä** (*equation of state*, EOS) äärimmäisissä paineissa. Mittaamalla pelkästään shokkiaallon nopeuden $`U_s`$ ja hiukkasnopeuden $`u_p`$ (tyypillisesti nopeusinterferometrialla, **VISAR**, sekä impedanssisovituksella tunnettuun standardimateriaaliin kuten kvartsiin), RH-yhtälöt määräävät suoraan paineen, tiheyden ja sisäenergian:

```math
p - p_0 = \rho_0 U_s u_p, \qquad \frac{\rho}{\rho_0} = \frac{U_s}{U_s - u_p}, \qquad e - e_0 = \frac{1}{2}(p + p_0)\left(\frac{1}{\rho_0} - \frac{1}{\rho}\right).
```

Kaksivaiheisilla kevytkaasutykeillä (*two-stage light-gas guns*) saavutetaan satojen gigapascalien paineet, mutta suurienergiset laserjärjestelmät — **OMEGA** (University of Rochester, LLE) ja **National Ignition Facility (NIF)** (Lawrence Livermore National Laboratory) — ovat ulottaneet Hugoniot- ja ramppipuristusmittaukset **terapascal-luokkaan** ($`1\ \text{TPa} = 10\ \text{Mbar} = 10^3\ \text{GPa}`$):
- **Hicks ym. (2008)** mittasivat OMEGA-laserilla ja VISAR-interferometrialla timantin pää-Hugoniot-käyrän painevälillä $`600\text{–}1900\ \text{GPa}`$ ($`6\text{–}19\ \text{Mbar}`$) $`0{,}3\text{–}1{,}1\ \%`$:n shokkinopeustarkkuudella ja $`1{,}2\text{–}2{,}7\ \%`$:n tiheystarkkuudella, kartoittaen timantin sulamisalueen negatiivisen kulmakertoimen ja kiinteä–neste-rinnakkaiseloalueen ($`6\text{–}10\ \text{Mbar}`$).
- **Smith ym. (2014)** suorittivat NIF-laitteistolla shokittoman (kvasiiisentropisen) ramppipuristuksen timantille aina **$`5\ \text{TPa}`$:iin** ($`50\ \text{Mbar}`$) saakka tuottaen kokeellisia rajoituksia hiilirikkaiden eksoplaneettojen sisäosien ja elektronidegeneroituneen aineen tilanyhtälöille.
- **Kritcher ym. (2020)** yhdistivät laboratorio-Hugoniot-fysiikan suoraan astrofysiikkaan (vrt. luku 1.1) mittaamalla NIF-laitteistolla pallomaisilla laseriskuilla hiilivetynäytteiden (CH) pää-Hugoniot-käyrän painevälillä **$`100\text{–}450\ \text{Mbar}`$ ($`10\text{–}45\ \text{TPa}`$)** alle $`5\ \%`$:n tarkkuudella. Mittaukset testasivat suoraan valkoisten kääpiöiden hiilipitoisten ulkovaippojen tilanyhtälöä ja vahvistivat hiilen sisäkuoren (K-kuoren) ionisaation ja elektronidegeneraatiopaineen aiheuttaman kokoonpuristuvuuden kasvun.

---

### 2.4 Pyörivät detonaatiomoottorit (RDE) ja vinot detonaatioaaltomoottorit (ODWE)

Ilmailu- ja avaruuspropulsiossa klassiset suihku- ja rakettimoottorit perustuvat aliääniseen deflaagraatiopolttoon likimain vakiopaineessa (**Brayton-kiertoprosessi**), johon liittyy pysähtymispaineen menetys ja suuri entropiantuotto. Detonaatioperustainen **paineenkasvupoltto** (*pressure-gain combustion*, PGC) hyödyntää lähellä Chapman–Jouguet-pistettä etenevää detonaatioaaltoa, jonka tuottama paineen ja tiheyden nousu vähentää entropiantuottoa vapautuvaa lämpöyksikköä kohden ja nostaa teoreettista termodynaamista hyötysuhdetta.

#### Termodynaaminen kiertoprosessianalyysi: Fickett–Jacobs vs. Brayton

- **Heiser ja Pratt (2002)** esittivät klassisen analyyttisen kiertoprosessivertailun ihannekaasumallilla (vakio-$`\gamma`$) osoittaen, että ideaalisen detonaatiokiertoprosessin terminen hyötysuhde ylittää selvästi vakiopaineisen Brayton-kiertoprosessin erityisesti matalilla ja keskitason puristussuhteilla.
- **Wintenberger ja Shepherd (2006)** formalisoivat etenevien detonaatioiden termodynaamisen hyötysuhteen ylärajan **Fickett–Jacobs (FJ) -kiertoprosessin** avulla sisällyttäen laskelmiin todellisen tasapainokemian ja korkean lämpötilan dissosiaation. He osoittivat, että vaikka molekyylien dissosiaatio ja muuttuva ominaislämpösuhde kaventavat ideaalista etua, FJ-kiertoprosessi tarjoaa johdonmukaisesti Brayton-prosessia korkeamman mekaanisen työn potentiaalin — edellyttäen, että käytännön moottorihäviöt (kuten vinot shokkiaallot, ennenaikainen parasiittinen deflaagraatio, sekoittumishäviöt ja polttoaineen syöttökanavan takaisinvirtaus) pysyvät hallinnassa.

#### Pyörivät detonaatiomoottorit (RDE / RDRE) ja lentotodennukset

Pyörivässä detonaatiomoottorissa (*Rotating Detonation Engine*, RDE) rengasmaisessa palokammiossa kiertää jatkuvasti yksi tai useampi yliääninen detonaatioaalto sytyttäen aksiaalisesti syötetyn tuoreen polttoaine–hapetinseoksen. Näin vältetään pulssidetonaatiomoottoreiden (PDE) toistuvan uudelleensytytyksen ja venttiilien tarve ja saadaan kvasijatkuva työntövoima kompaktissa rakenteessa. Viime vuosien historiallisia virstanpylväitä ovat:
- **JAXA:n ja Nagoyan yliopiston S-520-31-luotainraketti (2021)**: 27. heinäkuuta 2021 laukaistu luotainraketti suoritti **maailman ensimmäisen detonaatiomoottorin avaruuslentotodennuksen** (Goto ym. 2023). Avaruudessa kuuden sekunnin ajan toiminut RDE tuotti aikakeskiarvoistetun työntövoiman **$`518\ \text{N}`$**, ominaisimpulssin **$`290 \pm 18\ \text{s}`$** massavirralla $`182 \pm 11\ \text{g s}^{-1}`$ ja **$`20\ \text{kHz}`$**:n detonaatiotaajuuden (samalla lennolla testattiin myös pulssidetonaatiomoottori).
- **NASA Marshall Space Flight Centerin (MSFC) 3D-tulostettu RDRE (2023)**: NASA suoritti täysikokoisella, lisäävällä valmistuksella tehdyllä pyörivällä detonaatiorakettimoottorilla (*Rotating Detonation Rocket Engine*, RDRE) ennätyksellisen **251 sekunnin** yhtäjaksoisen kuumakoekäytön saavuttaen yli **5 800 paunan ($`\approx 26\ \text{kN}`$)** työntövoiman, mikä osoitti rengasmaisen detonaatiokammion lämpöteknisen kestävyyden tulevien Kuu- ja Mars-laskeutujien propulsiojärjestelmiin.

#### Vinot detonaatioaaltomoottorit (ODWE) hypersoonisessa lennossa

Hypersoonisilla lentonopeuksilla ($`M_\infty \gtrsim 5`$) tavanomaisten scramjet-moottoreiden (yliäänipalamispatoputkimoottoreiden) keskeinen rajoite on polttoaineen sekoittumiseen ja deflaagraatiopalamiseen kuluva pitkä palokammio sekä virtauksen hidastamisesta aiheutuva lämpö- ja painehäviö. **Vinossa detonaatioaaltomoottorissa** (*Oblique Detonation Wave Engine*, ODWE) nopea sekoitettu virtaus johdetaan kiilapinnalle, johon stabiloituu seisova **vino detonaatioaalto**. Sen olemassaolo ja vakaus määräytyvät suoraan kaksiulotteisen vinon Rankine–Hugoniot-detonaatiopolaarin sekä Chapman–Jouguet-kulmaehdon kautta (jossa shokkiaallon normaalikomponentti saavuttaa CJ-nopeuden).

Kokeellisesti seisovan vinon detonaatioaallon stabilointi on pitkään ollut äärimmäisen haastavaa. Merkittävä läpimurto saavutettiin, kun **Rosato, Thornton, Sosa, Bachman, Goodwin ja Ahmed (2021)** onnistuivat ensimmäistä kertaa stabiloimaan seisovan detonaatioaallon hypersoonisessa suuren entalpian virtauskanavassa (**Mach 5** -tulovirtauksessa) rampin avulla, todistaen ODWE-konseptin kokeellisen toteutettavuuden hypersoonisessa propulsiossa.

---

## 3. Poikkitieteellinen vertailutaulukko

Seuraava taulukko tiivistää ZND-, Rankine–Hugoniot- ja Chapman–Jouguet-fysiikan tyypilliset suuruusluokat ja hallitsevat mekanismit käsitellyissä tutkimuskohteissa:

| Tutkimuskohde | Tyypillinen paine / energiatiheys | Lämpötila / energia | Aallon nopeus $`D`$ tai $`v_w`$ | ZND- tai relaksaatiovyöhykkeen skaala | Tilanyhtälö (EOS) ja keskeinen RH/CJ/ZND-ilmiö |
| :--- | :--- | :--- | :--- | :--- | :--- |
| **Tyypin Ia supernova (C–O WD)** | $`\rho_0 \sim 10^6\text{–}3\times 10^9\ \text{g cm}^{-3}`$ | $`T \sim 10^9\text{–}10^{10}\ \text{K}`$ | $`(1{,}1\text{–}1{,}3)\times 10^4\ \text{km s}^{-1}`$ | $`< 1\ \text{mm}`$ (C) $`\to`$ $`\text{m}\text{–}100\ \text{km}`$ (O/Si–NSE) | Relativistinen elektronidegeneraatio; DDT, kaksoisdetonaatio ja patologinen ominaisarvodetonaatio ($`\rho_0 \gtrsim 2\times 10^7\ \text{g cm}^{-3}`$) |
| **Neutronitähden superpurkaus** | $`y_{\text{ign}} \sim 10^{12}\ \text{g cm}^{-2}`$ | Termonukleaarinen C/He-palaminen | Yliääninen C-detonaatio / Coriolis-rajoitettu He-deflaagraatio | Pystysuuntainen sammumisraja $`y_{\text{det}} \approx 2\times 10^{11}\ \text{g cm}^{-2}`$ | Degeneroitunut meri/kuori; detonaation irtaantuminen shokiksi sytyttää He-esipurkauksen |
| **Kosmologinen faasimuutos (EWPT)** | $`\alpha = \Delta V / \rho_{\text{rad}}`$ (sähköheikko skaala $`T \sim 100\ \text{GeV}`$) | Relativistinen säteilyplasma | $`c_s = 0{,}577c`$, hybridit $`c_s < v_w < v_J`$, detonaatiot $`v_w \ge v_J`$ | Mikroskooppinen kuplaseinämä vs. makroskooppinen shokki-/harvenemiskuori | Relativistinen pussimalli; RH-hyppäysehdot määräävät LISA-gravitaatioaallot ($`\kappa_v`$) ja EWBG:n |
| **Detonaationanotimantit (Comp B / TNT–RDX)** | $`P_{\text{CJ}} \approx 20\text{–}30\ \text{GPa}`$ (standardi-Comp B: $`\approx 29\text{–}29{,}5\ \text{GPa}`$) | $`T_{\text{CJ}} \approx 3000\text{–}4000\ \text{K}`$ | $`7{,}9\text{–}8{,}0\ \text{km s}^{-1}`$ (Comp B) | Kondensaatio ja aggregoituminen $`\sim 0{,}1\text{–}0{,}2\ \mu\text{s}`$; primaarikide $`4\text{–}5\ \text{nm}`$ | Tiheä reaktiokaasu + hiilifaasidiagrammi; kineettinen jäädytys Taylor-harvenemisaallossa |
| **Polymorfiset shokkimuutokset ($`\alpha\to\epsilon`$ Fe, grafiitti $`\to`$ timantti)** | $`13\ \text{GPa}`$ (Fe); $`19{,}6\text{–}228\ \text{GPa}`$ (C) | Shokkilämpeneminen kiinteässä faasissa | $`\sim 5\text{–}15\ \text{km s}^{-1}`$ | Nanosekuntiluokan kidefaasimuutos | Hugoniot-käyrän taitos (*cusp*) $`\implies`$ Bethe–Weyl-ehdon rikkoutuminen ja moniaaltorakenne (P1 + P2) |
| **Laser-Hugoniot EOS (OMEGA / NIF)** | $`0{,}6\text{–}45\ \text{TPa}`$ ($`6\text{–}450\ \text{Mbar}`$) | Lämmin tiheä aine / degeneroitunut plasma | Kymmeniä–satoja $`\text{km s}^{-1}`$ | Nanosekuntien shokki- ja ramppipuristusaika | Suora RH-tilanyhtälömittaus (VISAR); timantin sulaminen ja K-kuoren ionisaatio valkoisten kääpiöiden vaippaolosuhteissa |
| **Propulsio: RDE ja ODWE** | Palokammio / shokkivaihe $`\text{MPa}`$-luokassa | $`\sim 2500\text{–}3500\ \text{K}`$ | $`\sim 1{,}5\text{–}3\ \text{km s}^{-1}`$ (RDE: $`20\ \text{kHz}`$ S-520-31:ssä; ODWE: Mach 5) | mm–cm solurakenne ja induktiovyöhyke | Paineenkasvupoltto (Fickett–Jacobs vs. Brayton); vinon detonaatioaallon CJ-polaari |

---

## Lähdeluettelo

### Astrofysiikka ja kosmologia

- **Caprini, C., Chala, M., Dorsch, G. C., Hindmarsh, M., Huber, S. J., Konstandin, T., Kozaczuk, J., Nardini, G., No, J. M., Rummukainen, K., Schwaller, P., Servant, G., Tranberg, A., & Weir, D. J. (2020).** Detecting gravitational waves from cosmological phase transitions with LISA: an update. *Journal of Cosmology and Astroparticle Physics*, JCAP 03 (2020) 024. DOI: `10.1088/1475-7516/2020/03/024` (arXiv:1910.13125).
- **Cavecchi, Y., Watts, A. L., Braithwaite, J., & Levin, Y. (2013).** Flame propagation on the surfaces of rapidly rotating neutron stars during Type I X-ray bursts. *Monthly Notices of the Royal Astronomical Society*, 434(4), 3526–3541. DOI: `10.1093/mnras/stt1273`.
- **Cline, J. M., & Kainulainen, K. (2020).** Electroweak baryogenesis at high bubble wall velocities. *Physical Review D*, 101(6), 063525. DOI: `10.1103/PhysRevD.101.063525`.
- **Espinosa, J. R., Konstandin, T., No, J. M., & Servant, G. (2010).** Energy Budget of Cosmological First-order Phase Transitions. *Journal of Cosmology and Astroparticle Physics*, JCAP 06 (2010) 028 (arXiv:1004.4187).
- **Fryxell, B. A., & Woosley, S. E. (1982a).** A two-dimensional model for gamma-ray bursts. *The Astrophysical Journal*, 258, 733–739.
- **Fryxell, B. A., & Woosley, S. E. (1982b).** Finite propagation time in multidimensional thermonuclear runaways. *The Astrophysical Journal*, 261, 332–336.
- **Gamezo, V. N., Khokhlov, A. M., & Oran, E. S. (2005).** Three-Dimensional Delayed-Detonation Model of Type Ia Supernovae. *The Astrophysical Journal*, 623(1), 337–345.
- **Gamezo, V. N., Wheeler, J. C., Khokhlov, A. M., & Oran, E. S. (1999).** Multilevel Structure of Cellular Detonations in Type Ia Supernovae. *The Astrophysical Journal*, 512, 827–842.
- **Khokhlov, A. M. (1989).** The structure of detonation waves in supernovae. *Monthly Notices of the Royal Astronomical Society*, 239, 785–808.
- **Khokhlov, A. M. (1991).** Delayed detonation model for type Ia supernovae. *Astronomy and Astrophysics*, 245, 114–128.
- **Polin, A., Nugent, P., & Kasen, D. (2019).** Observational Predictions for Sub-Chandrasekhar Mass Explosions: Further Evidence for Multiple Progenitor Systems for Type Ia Supernovae. *The Astrophysical Journal*, 873(2), 84. DOI: `10.3847/1538-4357/aafb6a` (arXiv:1811.07127).
- **Seitenzahl, I. R., Ciaraldi-Schoolmann, F., Röpke, F. K., Fink, M., Hillebrandt, W., Kromer, M., Pakmor, R., Ruiter, A. J., Sim, S. A., & Taubenberger, S. (2013).** Three-dimensional delayed-detonation models with nucleosynthesis for Type Ia supernovae. *Monthly Notices of the Royal Astronomical Society*, 429(2), 1156–1172. DOI: `10.1093/mnras/sts402`.
- **Sharpe, G. J. (1999).** The structure of steady detonation waves in Type Ia supernovae: pathological detonations in C–O cores. *Monthly Notices of the Royal Astronomical Society*, 310(4), 1039–1052. DOI: `10.1046/j.1365-8711.1999.03023.x`.
- **Shen, K. J., Kasen, D., Miles, B. J., & Townsley, D. M. (2018).** Sub-Chandrasekhar-mass White Dwarf Detonations Revisited. *The Astrophysical Journal*, 854(1), 52. DOI: `10.3847/1538-4357/aaa8de` (arXiv:1706.01898).
- **Spitkovsky, A., Levin, Y., & Ushomirsky, G. (2002).** Propagation of Thermonuclear Flames on Rapidly Rotating Neutron Stars: Extreme Weather during Type I X-Ray Bursts. *The Astrophysical Journal*, 566(2), 1018–1038 (astro-ph/0108074).
- **Steinhardt, P. J. (1982).** Relativistic detonation waves and bubble growth in false vacuum decay. *Physical Review D*, 25, 2074–2085.
- **Weinberg, N. N., & Bildsten, L. (2007).** Carbon Detonation and Shock-Triggered Helium Burning in Neutron Star Superbursts. *The Astrophysical Journal*, 670, 1291–1300.
- **Zingale, M., Timmes, F. X., Fryxell, B., Lamb, D. Q., Olson, K., Calder, A. C., Dursi, L. J., Ricker, P., Rosner, R., MacNeice, P., & Tufo, H. M. (2001).** Helium Detonations on Neutron Stars. *The Astrophysical Journal Supplement Series*, 133, 195–220.

### Materiaalitiede, shokkifysiikka ja propulsio

- **Bagge-Hansen, M., Lauderbach, L. M., Hodgin, R., Bastea, S., Fried, L., Jones, A., van Buuren, T., Hansen, D., Benterou, J., May, C., Graber, T., Jensen, B. J., Ilavsky, J., & Willey, T. M. (2015).** Measurement of carbon condensates using small-angle x-ray scattering during detonation of the high explosive hexanitrostilbene. *Journal of Applied Physics*, 117(24), 245902. DOI: `10.1063/1.4922866`.
- **Bagge-Hansen, M., Bastea, S., Hammons, J. A., Nielsen, M. H., Lauderbach, L. M., Hodgin, R. L., Pagoria, P., May, C., Aloni, S., Jones, A., Shaw, W. L., Bukovsky, E. V., Sinclair, N., Gustavsen, R. L., Watkins, E. B., Jensen, B. J., Dattelbaum, D. M., Firestone, M. A., Huber, R. C., Ringstrand, B. S., Lee, J. R. I., van Buuren, T., Fried, L. E., & Willey, T. M. (2019).** Detonation synthesis of carbon nano-onions via liquid carbon condensation. *Nature Communications*, 10, 3819. DOI: `10.1038/s41467-019-11666-z`.
- **Bancroft, D., Peterson, E. L., & Minshall, S. (1956).** Polymorphism of Iron at High Pressure. *Journal of Applied Physics*, 27(3), 291–298.
- **Bataev, I. A., Tanaka, S., Zhou, Q., Lazurenko, D. V., Jorge Junior, A. M., Bataev, A. A., Hokamoto, K., Mori, A., & Chen, P. W. (2019).** Towards better understanding of explosive welding by combination of numerical simulation and experimental study. *Materials & Design*, 169, 107649. DOI: `10.1016/j.matdes.2019.107649`.
- **Cowan, G. R., & Holtzman, A. H. (1963).** Flow Configurations in Colliding Plates: Explosive Bonding. *Journal of Applied Physics*, 34(4), 928–939. DOI: `10.1063/1.1729565`.
- **Danilenko, V. V. (2004).** On the history of the discovery of nanodiamond synthesis. *Physics of the Solid State*, 46(4), 595–599.
- **Erskine, D. J., & Nellis, W. J. (1991).** Shock-induced martensitic phase transformation of oriented graphite to diamond. *Nature*, 349, 317–319. DOI: `10.1038/349317a0`.
- **Firestone, M. A., Dattelbaum, D. M., Podlesak, D. W., Gustavsen, R. L., Huber, R. C., Ringstrand, B. S., Watkins, E. B., Jensen, B., Willey, T., Lauderbach, L., Hodgin, R., Bagge-Hansen, M., van Buuren, T., Seifert, S., & Graber, T. (2017).** Structural evolution of detonation carbon in Composition B by X-ray scattering. *AIP Conference Proceedings*, 1793, 030010. DOI: `10.1063/1.4971468`.
- **Goto, K., Matsuoka, K., Matsuyama, K., Kawasaki, A., Watanabe, H., Itouyama, N., Ishihara, K., Buyakofu, V., Noda, T., Kasahara, J., Matsuo, A., Funaki, I., Nakata, D., Uchiumi, M., Habu, H., Takeuchi, S., Arakawa, S., Masuda, J., Maehara, K., Nakao, T., & Yamada, K. (2023).** Space Flight Demonstration of Rotating Detonation Engine Using Sounding Rocket S-520-31. *Journal of Spacecraft and Rockets*, 60(1), 273–285. DOI: `10.2514/1.A35401`.
- **Greiner, N. R., Phillips, D. S., Johnson, J. D., & Volk, F. (1988).** Diamonds in detonation soot. *Nature*, 333(6172), 440–442.
- **Hammons, J. A., Nielsen, M. H., Bagge-Hansen, M., Bastea, S., May, C., Shaw, W. L., Martin, A., Li, Y., Sinclair, N., Lauderbach, L. M., Hodgin, R. L., Orlikowski, D. A., Fried, L. E., & Willey, T. M. (2021).** Submicrosecond Aggregation during Detonation Synthesis of Nanodiamond. *The Journal of Physical Chemistry Letters*, 12(22), 5286–5293. DOI: `10.1021/acs.jpclett.1c01209`.
- **Heiser, W. H., & Pratt, D. T. (2002).** Thermodynamic Cycle Analysis of Pulse Detonation Engines. *Journal of Propulsion and Power*, 18(1), 68–76.
- **Hicks, D. G., Boehly, T. R., Celliers, P. M., Bradley, D. K., Eggert, J. H., McWilliams, R. S., Jeanloz, R., & Collins, G. W. (2008).** High-precision measurements of the diamond Hugoniot in and above the melt region. *Physical Review B*, 78, 174102.
- **Kraus, D., Ravasio, A., Gauthier, M., Gericke, D. O., Vorberger, J., Frydrych, S., Helfrich, J., Fletcher, L. B., Schaumann, G., Nagler, B., Barbrel, B., Bachmann, B., Gamboa, E. J., Göde, S., Granados, E., Gregori, G., Lee, H. J., Neumayer, P., Schumaker, W., Döppner, T., Falcone, R. W., Glenzer, S. H., & Roth, M. (2016).** Nanosecond formation of diamond and lonsdaleite by shock compression of graphite. *Nature Communications*, 7, 10970.
- **Kritcher, A. L., Swift, D. C., Döppner, T., Bachmann, B., Benedict, L. X., Collins, G. W., DuBois, J. L., Elsner, F., Fontaine, G., Gaffney, J. A., Hamel, S., Lazicki, A., Johnson, W. R., Kostinski, N., Kraus, D., MacDonald, M. J., Maddox, B., Martin, M. E., Neumayer, P., Nikroo, A., Nilsen, J., Remington, B. A., Saumon, D., Sterne, P. A., Sweet, W., Correa, A. A., Whitley, H. D., Falcone, R. W., & Glenzer, S. H. (2020).** A measurement of the equation of state of carbon envelopes of white dwarfs. *Nature*, 584, 51–54.
- **Mochalin, V. N., Shenderova, O., Ho, D., & Gogotsi, Y. (2012).** The properties and applications of nanodiamonds. *Nature Nanotechnology*, 7(1), 11–23.
- **NASA Marshall Space Flight Center (2023).** *NASA's 3D-Printed Rotating Detonation Rocket Engine Test* (tiedote, joulukuu 2023: 251 s yhtäjaksoinen kuumakoekäyttö, $`> 5\,800\ \text{lbf} \approx 26\ \text{kN}`$ työntövoima).
- **Rosato, D. A., Thornton, M., Sosa, J., Bachman, C., Goodwin, G. B., & Ahmed, K. A. (2021).** Stabilized detonation for hypersonic propulsion. *Proceedings of the National Academy of Sciences of the United States of America (PNAS)*, 118(20), e2102244118. DOI: `10.1073/pnas.2102244118`.
- **Smith, R. F., Eggert, J. H., Jeanloz, R., Duffy, T. S., Braun, D. G., Patterson, J. R., Rudd, R. E., Biener, J., Lazicki, A. E., Hamza, A. V., Wang, J., Braun, T., Benedict, L. X., Celliers, P. M., & Collins, G. W. (2014).** Ramp compression of diamond to five terapascals. *Nature*, 511, 330–333.
- **Thadhani, N. N. (1993).** Shock-induced chemical reactions and synthesis of materials. *Progress in Materials Science*, 37(2), 117–226. DOI: `10.1016/0079-6425(93)90002-3`.
- **Watkins, E. B., Velizhanin, K. A., Dattelbaum, D. M., Gustavsen, R. L., Aslam, T. D., Podlesak, D. W., Huber, R. C., Firestone, M. A., Ringstrand, B. S., Willey, T. M., Bagge-Hansen, M., Hodgin, R., Lauderbach, L., van Buuren, T., Sinclair, N., Rigg, P. A., Seifert, S., & Gog, T. (2017).** Evolution of Carbon Clusters in the Detonation Products of the Triaminotrinitrobenzene (TATB)-Based Explosive PBX 9502. *The Journal of Physical Chemistry C*, 121(41), 23129–23140. DOI: `10.1021/acs.jpcc.7b05637`.
- **Wintenberger, E., & Shepherd, J. E. (2006).** Thermodynamic Cycle Analysis for Propagating Detonations. *Journal of Propulsion and Power*, 22(3), 694–698. DOI: `10.2514/1.12775`.
