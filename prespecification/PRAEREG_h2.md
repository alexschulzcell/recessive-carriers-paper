# PRAEREG_h2 – Dominanzkoeffizient *h* über die Körpergröße hinaus (PNAS, Variante H2)

**Festgelegt am 15.12.2026, vor der Erstlesung des ersten Studienpaars.**
Zu diesem Zeitpunkt sind Suche und Vorfilter abgeschlossen (Stufe 24, 15.12.2026). Sie enthalten keine gelesenen Patientenwerte. Kein Trägereffekt der ausgewählten Paare wurde angesehen. Die verworfenen Werte der Stufe 23 werden nicht verwendet.
Grundlage: Konzept `Submission_PNAS/01_KONZEPT_H_ORGANE.md` (von Alex freigegeben am 15.12.2026), Stufe-24-Aufbau (`PRAEREG_stufe24.md`, `PLAN_STUFE24.md`; nicht eingefroren, durch dieses Dokument ersetzt).

## 1 Frage
Zeigen heterozygote Träger auch außerhalb der Körpergröße einen kleinen positiven Bruchteil des Patienteneffekts (*h* = β_het/β_hom > 0)? Ist er kleiner als die Hälfte (*h* < 0,5)? Ist er in allen Organen ähnlich?

## 2 Paare (blind für Trägereffekte)
- Ausgangsmenge: 1.172 Paare aus Stufe 24 (rezessives Gen mit erwarteter Richtung laut HPO, ≥ 10 pLoF-Träger in Genebass, 13 Merkmale).
- Regel (`10_h2_auswahl.py`): nur Paare mit Vorfilter „weiter“. Je Merkmal werden die **8 Paare mit den meisten Artikeln mit Treffer** genommen; Gleichstand: mehr Träger, dann Gensymbol. Gesamtcholesterin nur für Gene ohne LDL-Paar (dadurch entfällt es ganz).
- Ergebnis: **96 Paare in 70 Genen, 12 Merkmale, 6 Organe** (Blut: Hb, MCV; Knochen: eBMD; Leber: Albumin, Bilirubin; Lipide: HDL, LDL, TG; Lunge: FEV1, FVC; Niere: Phosphat, Harnsäure). Datei `daten/h2_paare.tsv`.
- Alle 96 Paare werden gelesen. Es wird nicht abgebrochen, wenn ein Ergebnis erreicht ist.

## 3 Ablauf
| Schritt | Wie |
|---|---|
| Pakete | `14_h2_pakete.py erst`: 12 Pakete à 8 Paare, nach Gen sortiert |
| Erstlesung | je Paket ein **Sonnet-Leser** (Subagent), höchstens 3 gleichzeitig. Er liest nur die Ausschnittdatei und die Cache-Volltexte und folgt `anleitung/LESEANLEITUNG.md` (Fassung 3, wie validiert; einzige Änderung: Pfad der Ausschnittdateien). Ausgabe `daten/lesung/h2_erst/paketN.jsonl` |
| Zweitlesung | `14_h2_pakete.py zweit`: alle „gefunden“ + 10 % der „nichts gefunden“ (mind. 2), neue Reihenfolge; getrennte Sonnet-Leser ohne Sicht auf die Erstlesung. Ausgabe `daten/lesung/h2_zweit/` |
| Prüfung | `05_pruefen.py h2_erst h2_zweit`: Zitat wörtlich, Zahlen in den genannten Zeilen, Umrechnung, Ampel, Vergleich der Lesungen |
| Autoren | Alex prüft am Text alle Paare mit roter oder gelber Ampel oder abweichender Zweitlesung, dazu 10 % der grünen. Änderungen nur bei Lesefehlern, jede mit Grund in `daten/h2_korrekturen.tsv`. Bei abweichenden Lesungen entscheiden die Autoren, welche den Regeln entspricht |
| Rechnung | `16_h2_auswertung.py <freigegeben.tsv>`, **genau einmal** |

Abweichung vom Konzept: Geplant war ein `claude -p`-Aufruf je Paar. Auf diesem Rechner gibt es weder Claude-CLI noch API-Schlüssel. Deshalb lesen Sonnet-Subagenten paketweise. Genau so wurde die Leseanleitung validiert.

## 4 Regeln für Patientenwerte
Wie `LESEANLEITUNG.md`: biallelische Patienten in genau diesem Gen; ≥ 3 Patienten mit Messwert; eine Studie je Paar (die mit den meisten unbehandelten Werten); alle Patienten mit Messwert; erster Zeitpunkt; jede Zahl mit Datei, Zeilennummer und wörtlichem Zitat; nur frei zugängliche Volltexte (PMC) und PubMed-Abstracts; nie schätzen.

## 5 Umrechnung und Berechnung
Unverändert aus Stufe 24 (`umrechnung.py`, `06_auswertung.py`):
- β_hom in SD: (a) SDS/z der Studie, (b) Kontrollgruppe der Studie, (b2) % vom Soll bei Lungenfunktion, (c) Erwachsene UKB, (d) Kinder Referenzbereich der Studie, (e) UKB, gekennzeichnet `UKB_Kind`. Für Knochendichte nur (a)/(b); Triglyceride, Bilirubin und Harnsäure log-normal; |SDS| ≤ 8.
- β_het: AstraZeneca-PTV (European), sonst Genebass sign(β)·z/√Träger × 0,767.
- *h* = β_het/β_hom, begrenzt auf [−2, 2]; nur Paare mit |β_hom| ≥ 0,5; SE = 1/(√Träger·|β_hom|); ein Wert je Gen (1/SE²-Mittel).
- Hauptanalyse: `behandelt = nein` und `akut = nein`.

## 6 Tests
- **H.1 (primär):** gewichteter Vorzeichenrangtest, Gewicht 1/SE, 100.000 Vorzeichenwechsel, einseitig *h* > 0. **Erfolg: P < 0,05.** Nicht testbar unter 20 Genen.
- **H.2:** derselbe Test für 0,5 − *h* > 0.
- **H.3 (beschreibend):** gewichteter Mittelwert je Organ mit 95-%-KI (Bootstrap über Gene, ab 3 Genen); Cochran-Q über die Organe.
- Immer berichtet: ungewichteter Wilcoxon; gewichteter Mittelwert mit KI; Median (IQR).
- Sensitivität: ohne die 2 einflussreichsten Gene; Gewicht je Gen ≤ 10 %; nur Erwachsene; ohne `UKB_Kind`; ohne begrenzte SDS; nur AZ; nur Genebass; nur übereinstimmende Lesungen; mit behandelten/akuten Werten.
- **Abb. 1B:** je Organ das Paar mit dem größten Gewicht (genauestes Paar), nicht das mit dem größten Effekt.

**Simulation** (`16_h2_auswertung.py --simulation`, Trägerzahlen der H2-Gene): Fehler 1. Art 4,6 % (20 Gene) bzw. 6,0 % (30 Gene). Power bei *h* = 1 %: 81 % (20 Gene), 87 % (25), 92 % (30), 98 % (40); bei *h* = 2 % und 20 Genen 98 %.

## 7 Validierung der Leseanleitung (vor dieser Festlegung, nur Größe-Paare aus Stufe 9)
- Lauf 1 (30 Paare): 23 gefunden; |SDS − Goldwert| ≤ 0,5 in 17; Median-Abweichung 0,03 SD.
- Lauf 2 (22 Paare): 20 gefunden; |SDS − Goldwert| ≤ 0,5 in 13; Median-Abweichung 0,20 SD.
- Abweichungen entstanden vor allem durch eine andere Studienwahl, kaum durch Lesefehler.

## 8 Was daraus folgt
- H.1 erfüllt: Die Aussage „Träger zeigen auch außerhalb der Größe einen kleinen Bruchteil des Patienteneffekts“ ist zulässig, mit Schätzwert und KI.
- H.1 nicht erfüllt: Die Aussage zu *h* bleibt auf die Größe beschränkt. Das Ergebnis wird trotzdem berichtet.
- Alle 96 Paare kommen mit Status, Quelle (PMID/PMCID), Fundstelle und wörtlichem Zitat ins Supplementary Dataset, auch „nichts gefunden“.

## 9 Prüfsummen (SHA-256)
| Datei | SHA-256 |
|---|---|
| `daten/h2_paare.tsv` | `aac81aacc6eadb95da6e61e538b5caeb3a599ca8d72325d10f387ef8342b9822` |
| `daten/h2_pakete_erst.tsv` | `98c5116b55a058204b296e5e2965cb37824736bfd57d7790d3ab6313615e6b51` |
| `anleitung/LESEANLEITUNG.md` | `f912b52caf60c09d25127d6298f12ad1f61490d817092d81815cf17823c48c98` |
| `skripte/gemein.py` | `ea29d3b84ed5dc5cdc420be3f998e275cd638fbf71c50597dffe017ef1dbe8b7` |
| `skripte/umrechnung.py` | `ba573e5f1a1472245e53757edbfecebbee58a08fff4c6326d4d77c282343288e` |
| `skripte/05_pruefen.py` | `4a5e5cc417d45c57f93a9cc71115e375db1f7cbdb103898d3c7bc85dcec6cdae` |
| `skripte/06_auswertung.py` | `7b1966f2c82539630f0b5cd56a3d15c119cb603b72c636f971f6c41a7f23e96a` |
| `skripte/10_h2_auswahl.py` | `11118333a554fb3d01b476ead6505b9346677f1b90e0f6da1a07b1b714a48e50` |
| `skripte/14_h2_pakete.py` | `a0ca059a1f49ccf36881e022aa2c7683e00adb31f848af2d9c5c85af99839763` |
| `skripte/16_h2_auswertung.py` | `f46648bc274dbf28ece8089d6a12ebf36858a1be2b92328824f200689b8f1b65` |
| `daten/paare24.tsv` | `bac8639e322a768527be96f6ec97442e3a6fe15b56cac36c1a40499b21017cd7` |
| `daten/vorfilter_paare24.tsv` | `238d4523984995863a8b6a6f3c50b62f6c1b385a6a888653a6148043ec8e8f93` |
| `daten/ausschnitte/` (96 H2-Dateien, sortiert verkettet) | `6c92dc69b58835824aa0b924eee48c6f9b549f440b79e23375eadb108434af69` |
