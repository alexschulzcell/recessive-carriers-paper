# PRAEREG_revision – Erweiterung der Merkmale (Stufe 22)

**Festgelegt am 01.12.2026, vor dem Download der unten genannten Daten.**
Anlass: AJHG-Gutachten AJHG-D-26-00988, Reviewer 2, Punkte 11–13 (Hören und Sehen fehlen, Nervensystem und Herz-Kreislauf dünn, Auswahl der 31 Merkmale begründen).

Was vorher bekannt war: alle Ergebnisse für die bisherigen 31 Merkmale (Skripte 14, 20, 31, 52, 53) und für die 122 ICD-10-Diagnosen aus PRAEREG_diagnosen.md (Skript 39); die Genebass-Phänotypliste (nur Metadaten: Feld, Beschreibung, Kategorie, Fallzahl). Für die unten aufgeführten neuen Merkmale und Diagnosen wurde **kein** Assoziationsergebnis angesehen oder geladen.

---

## 1. Frage
Gilt die Anreicherung von Träger-Assoziationen in organ-passenden Gen-Merkmal-Paaren (Test 1 der Studie) auch für Merkmale, die nicht zur ursprünglichen Auswahl gehörten? Und tragen Träger in Genen rezessiver Hör- bzw. Sehstörungen häufiger die entsprechenden Diagnosen?

## 2. Daten
Genebass (UK Biobank, 394.841 Exome), Gen-Burden-Tests mit den Variantenklassen pLoF, missense|LC und synonym, abgerufen über dieselbe API wie in Skript 13 bzw. 39a. Gene, Organzuordnung (HPO-Anteil ≥ 0,2), Gen-Filter (Genebass-Qualitätsflag, ≥ 10 Träger) und Kappung (*z*² ≤ 50 bzw. |*z*| ≤ √50) wie in den Skripten 14, 39 und 52.

### 2.1 Regel für neue kontinuierliche Merkmale
Aus der Genebass-Phänotypliste alle Merkmale, die **alle** Bedingungen erfüllen:
1. `trait_type = continuous`, beide Geschlechter, Modifier `irnt`;
2. n ≥ 100.000;
3. Kategorie „Blood assays“, „Urine assays“, „Cognitive function“ oder „Physical measures“ ohne „Anthropometry“ (Körpermaße und Körperzusammensetzung sind keinem Organ zugeordnet);
4. nicht schon unter den 31 Merkmalen der Studie;
5. gibt es mehrere Felder für dieselbe Messgröße (links/rechts, online/Zentrum, „best measure“, „predicted“, T-Score, Pulsrate aus zwei Messungen), zählt nur das Feld mit dem größten n; ist dieses Feld schon unter den 31 Merkmalen, entfällt die Messgröße;
6. eindeutige Zuordnung zu genau einem der 11 Organe nach Tabelle 2.2; sonst entfällt das Merkmal (Liste 2.3).

### 2.2 Ergebnis der Regel und Zuordnung (40 Merkmale)

| Organ | Merkmale (UKB-Feld) | n |
|---|---|---|
| Blut | Hämatokrit (30030), MCH (30050), MCHC (30060), RDW (30070), Thrombokrit (30090), MPV (30100), PDW (30110), Retikulozyten % (30240), Retikulozytenzahl (30250), mittleres Retikulozytenvolumen (30260), mittleres sphärisches Zellvolumen (30270), unreife Retikulozytenfraktion (30280), HLS-Retikulozyten % (30290), HLS-Retikulozytenzahl (30300) | 14 |
| Immunsystem | Monozyten (30130), Neutrophile (30140), Eosinophile (30150), Lymphozyten % (30180), Monozyten % (30190), Neutrophile % (30200), Eosinophile % (30210), Basophile % (30220), C-reaktives Protein (30710) | 9 |
| Niere | Mikroalbumin im Urin (30500), Kreatinin im Urin (30510), Kalium im Urin (30520), Natrium im Urin (30530) | 4 |
| Leber | direktes Bilirubin (30660), Gesamtprotein (30860) | 2 |
| Lipide | Apolipoprotein A (30630), Apolipoprotein B (30640), Lipoprotein(a) (30790) | 3 |
| Lunge | Peak expiratory flow (3064) | 1 |
| Herz-Kreislauf | Pulsrate (102), diastolischer Blutdruck (4079), Pulswellen-Reflexionsindex (4195), Pulswellen-Peak-to-Peak-Zeit (4196), Position der Pulswellen-Inzisur (4199), Position der Pulswellen-Schulter (4200), Arterial Stiffness Index (21021) | 7 |
| Glukose, Muskel, Nervensystem, Skelett | – (siehe 2.3) | 0 |

### 2.3 Durch die Regel ausgeschlossen
- **Nicht eindeutig einem Organ zuzuordnen:** alkalische Phosphatase (30610; Leber und Knochen), Calcium (30680; Knochen, Niere, Nebenschilddrüse), Vitamin D (30890; Ernährung, Sonnenlicht), IGF-1 (30770; in der Studie bereits Gegenprobe für Wachstum), SHBG (30830) und Testosteron (30850; geschlechtsspezifisch).
- **Dubletten nach Regel 5:** Fluid Intelligence online (20191; Messgröße schon über 20016 in der Studie), Handkraft links (46; rechts 47 in der Studie), Fersen-BMD-Felder (78, 4105, 4106, 4124, 4125; eBMD in der Studie), FEV1/FVC „best measure“ und „predicted“ (20150, 20151, 20153, 20154), Pulsrate aus der Arterial-Stiffness-Messung (4194; Dublette von 102).
- **Kategorie Anthropometry** (Regel 3): alle Körpermaß- und Impedanzfelder.
- Für das Nervensystem erfüllt kein weiteres kognitives Merkmal die Regel. Das Nervensystem bleibt deshalb bei zwei kontinuierlichen Merkmalen, ergänzt durch die 22 Nervensystem-Diagnosen aus PRAEREG_diagnosen.md.

### 2.4 Ohr und Auge (Diagnosen)
Genebass enthält keine kontinuierlichen Hör- oder Sehmerkmale. Deshalb zwei neue Organe, Zuordnung der Gene wie bisher (Anteil der HPO-Terme aller OMIM-Erkrankungen des Gens im Teilbaum ≥ 0,2):
- **Ohr:** HPO-Teilbaum HP:0000598 (Abnormality of the ear). Diagnosen (ICD-10 first occurrence): **H90** (konduktiver und sensorineuraler Hörverlust), **H91** (sonstiger Hörverlust).
- **Auge:** HPO-Teilbaum HP:0000478 (Abnormality of the eye). Diagnosen: **H35** (sonstige Netzhauterkrankungen, enthält die hereditären Netzhautdystrophien H35.5), **H54** (Blindheit und Sehbehinderung).

Die Organanteile der bisherigen 11 Organe bleiben unverändert. Gen-Universum für Ohr und Auge sind alle rezessiven Gene mit Organprofil (≥ 3 HPO-Terme), auch wenn sie keinem der 11 Organe zugeordnet sind. Viele Gene nicht-syndromaler Taubheit oder Netzhautdystrophie gehören zu keinem der 11 Organe.

## 3. Tests

**T22.1 (primär): Organ-Anreicherung in den 40 neuen kontinuierlichen Merkmalen.**
Gene wie in Skript 52 (mindestens einem der 11 Organe zugeordnet). Modell wie in Skript 52, nur mit den 40 neuen Merkmalen und pLoF:
*z*²~gt~ (gekappt bei 50) = *a*~g~ + *b*~t~ + δ·*x*~gt~ + *e*~gt~, mit *x*~gt~ = 1, wenn Merkmal *t* zu einem Organ von Gen *g* gehört.
P-Wert: Permutation der Organlabel-Mengen zwischen Genen (B = 1.000), einseitig.
**Erfolg:** δ > 0 und P < 0,05.
Zusätzlich berichtet: 95-%-KI (cluster-robust nach Gen) mit Wald-P, Permutation innerhalb von Strata (LOEUF-Dezil × Länge-Quintil × Trägerzahl-Quintil), Missense, synonym (Negativkontrolle), jedes Organ einzeln (deskriptiv).

**T22.2 (primär): Ohr und Auge.**
Matrix: vorzeichenbehaftetes Burden-*z* (positiv = mehr Diagnosen bei Trägern, |*z*| ≤ √50) für alle Gene des Universums (2.4) × die vier neuen Diagnosen und die 122 Diagnosen aus PRAEREG_diagnosen.md. Gen- und Diagnose-Effekte als Fixeffekte (wie Skript 52). Für jedes der zwei Organe: δ = mittlerer Überschuss von *z* in den Paaren (Gen des Organs × Diagnose des Organs), Permutation der Organzugehörigkeit zwischen Genen (B = 10.000), einseitig.
**Erfolg:** je Organ δ > 0 und P < 0,025 (Bonferroni für zwei Organe), pLoF. Missense und synonym werden zusätzlich berichtet (synonym als Negativkontrolle).
Erwartung, vorab festgehalten: Die Diagnosen sind selten und unspezifisch (z. B. altersbedingter Hörverlust, Makuladegeneration), die Power ist gering. Ein negatives Ergebnis wird berichtet.

**T22.3 (sekundär, ohne Erfolgskriterium): Gesamtbild.** Modell wie T22.1 über alle 31 + 40 Merkmale gemeinsam; pLoF, Missense, synonym.

**Nicht Teil dieser Festlegung:** neue Richtungsterme für Test 2 (Richtung). Test 2 bleibt auf den 31 Merkmalen.

## 4. Auswertung und Bericht
Download: Skript `55a_download_revision_traits.py`; Auswertung: Skript `55_trait_extension.py`. Die Ergebnisse kommen unabhängig vom Ausgang ins Manuskript (Results, Abschnitt Organ-Anreicherung, und Ergebnistabelle). Abweichungen von diesem Dokument werden als solche benannt.
