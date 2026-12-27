# Progetto Bioinfo · Roadmap v1.3

**Francesco Reiff · BSB · 27 dicembre 2026**  
**Stato** — Roadmap definitiva. Protocollo da chiudere al checkpoint 1. Nessuna analisi avviata.

Obiettivo scientifico — Studiare la risposta trascrizionale immediata delle PBMC all’esercizio in quattro soggetti anziani, caratterizzarne il modulo fisico e confrontarlo con il nucleo conservato, due condizioni cliniche e cinque farmaci.

Riferimenti — Assignment Reiff, pp. 1–4, dispensa BSB, capp. 15–17 e 29–30, [Ruple et al., 2025](https://doi.org/10.1152/ajpendo.00169.2025).

## Regole di approvazione e dipendenze

Gli ID originali restano stabili. Le scelte numeriche e algoritmiche seguenti sono **proposte della v1.3**, salvo i vincoli attribuiti alla consegna. L’approvazione del piano autorizzerà la preparazione. Il protocollo datato di fase 1 dovrà precedere l’esame dei risultati locali. Ogni modifica successiva riporterà motivo, data, risultati già osservati, versione e analisi da ripetere. Le varianti suggerite dai risultati saranno esplorative.

- Percorso principale 0 → 1 → 2 → 3. Da 3.5 partono 4 e 5.1. Per 5.5 occorrono 4.2–4.3 e 5.4. Per 5.7 basta conoscere l’intersezione con i DEG.
- Dopo 1.4 preparare indipendentemente 6.1–6.2, 6.3a e 7.1. La proiezione 6.3b richiede 5.1–5.2 e 6.3a. Per 6.4 servono 6.2 e 6.3b. Per 7.2 servono 7.1 e 6.3b. Per 7.5 servono 5.4 e 7.3. La fase 8 integra tutti i rami.
- **Esiti ammessi per attività** — verificata, non applicabile con motivazione, non stimabile con evidenza, bloccata. Un problema di accesso non equivale a un insieme biologicamente vuoto. Un requisito obbligatorio irrisolto resta aperto fino a chiarimento del docente. Proseguire con le attività indipendenti.

## Fase 0 — Analisi e pianificazione

- **0.1** Riesame dei documenti di progetto e delle indicazioni d’esame.
- **0.2** Mappa dei requisiti. Parte 1, Task 1–2 → fase 2, Task 3 → fase 3, Task 4–5 → fase 4. Parte 2, A → fase 5, B → fase 6, C → fase 7. Notes → 5–8.
- **0.3** Raccordo con la dispensa. Verificare le convenzioni sulle distanze e distinguere gli approfondimenti didattici dagli obblighi della traccia.
- **0.4** Revisione del piano, delle eccezioni e delle dipendenze nella presente v1.3.
- **0.5** Finalizzazione del piano. L’avvio operativo richiede autorizzazione separata.

**Checkpoint 0** — Fermarsi qui fino all’approvazione.

## Fase 1 — Preparazione scientifica e tecnica

**1.1 · Scheda del paper.** 1.1.1 Inquadramento biologico e passaggio sulla sarcopenia. 1.1.2 Disegno, soggetti e tempi. 1.1.3 Metodi e soglie originali. 1.1.4 Estrarre i confronti pertinenti da Figura 1 e Tabella 3. 1.1.5 Verificare Figura 2A, Figura 3A e materiale supplementare. Distinguere risultati pubblicati e ipotesi da valutare. La sarcopenia è citata nel contesto dell’invecchiamento, senza costituire una diagnosi dei partecipanti.

**1.2 · Ambiente e tracciabilità.** 1.2.1 Valutare Linux/WSL2. 1.2.2 Stimare disco, RAM e tempi per FASTQ, indice e interattoma. 1.2.3 Separare dati grezzi, derivati, codice e report. 1.2.4 Predisporre controllo di versione, ambiente bloccato, registro di parametri, seed, release, URL, date, checksum e permessi di redistribuzione. Escludere credenziali e contenuti con restrizioni dal repository pubblico.

**1.3 · Manifest dei campioni.** 1.3.1 Incrociare GSE293163 e PRJNA1243092. 1.3.2 Riconciliare GSM e tutte le run SRA per campione. 1.3.3 Verificare tecnologia, layout e strandedness disponibile, annotando eventuali dati ignoti. 1.3.4 Produrre la tabella campione–soggetto–condizione–run. Più run tecniche dello stesso campione non aumentano le repliche biologiche. 1.3.5 Registrare batch di preparazione e sequenziamento disponibili, incrociarli con soggetto e condizione e documentare metadati mancanti. Valutare rango, contrasto e gradi di libertà residui (3 nel modello base). Includere batch tecnici pertinenti se stimabili e con adeguata replicazione, evitando termini ridondanti col soggetto. Se batch e condizione sono completamente confusi, sospendere l’inferenza sull’esercizio e consultare il docente (dispensa § 15.1.1).

| Soggetto | Pre | Post |
|---|---|---|
| 08 | GSM8877704 | GSM8877705 |
| 09 | GSM8877706 | GSM8877707 |
| 10 | GSM8877708 | GSM8877709 |
| 11 | GSM8877710 | GSM8877711 |

**1.4 · Fattibilità e protocollo.** Per STRING fisico umano, DisGeNET e DrugBank verificare accesso effettivo, campi, completezza dell’export, limiti, licenze d’uso e condivisione. Provare una consultazione autorizzata rappresentativa e verificare la disponibilità delle due condizioni e dei cinque record. Documentare la procedura di riacquisizione per dati non distribuibili. Verificare anche trascrittoma, gene set e tabelle di conversione. Se una fonte richiesta è inaccessibile, identificare il ramo bloccato e concordare l’alternativa con il docente prima di sostituirla. Per STRING fissare file, campi, scala, canali ammessi, trattamento delle evidenze trasferite e criterio booleano di ammissione degli archi. Distinguere il punteggio fisico combinato dalle evidenze richieste. Se i campi non consentono il filtro, risolvere la discrepanza prima di costruire la rete.

**Registro da chiudere entro il checkpoint 1** — Le attività successive applicheranno queste scelte.

| ID | Specifica primaria proposta | Motivo |
|---|---|---|
| 3.1 | DESeq2, soggetto come fattore, ~ soggetto + condizione, pre come riferimento, Wald post/pre. Prefiltro di almeno 10 conteggi stimati in almeno 4 campioni. Filtraggio indipendente DESeq2 con alpha 0,05, BH, padj finito < 0,05, nessuna ulteriore soglia di effetto. | Il filtro ammette espressione concentrata in una condizione. Le quattro coppie controllano la variabilità tra individui. |
| 3.4, 5.1 | Ordinare i significativi per padj crescente, poi p grezzo crescente e ID genico stabile crescente. Prendere i primi 20 per la tabella e i primi 200 per il modulo, oppure tutti se insufficienti. | Stesso criterio riproducibile, indipendente da segno, annotazione e connettività. Il limite superiore conserva fino a 200 geni come nell’esempio della consegna. |
| 3.5, 4.1 | GSEA preranked con clusterProfiler su GO Biological Process umano, statistica Wald decrescente, ID stabile per parità. Gene set di 15–500 geni dopo intersezione, BH < 0,05 sull’intera collezione testata, seed 42. Fissare versione delle annotazioni e parametri del motore. | Mantenere direzione e informazione dai geni sub-soglia con quattro coppie. Nessuna selezione di termini in base alla concordanza col paper. |
| 5.2–5.4 | STRING umano, rete physical, evidenza sperimentale o da database curato di complessi fisici, esclusione delle sole inferenze, punteggio fisico ≥ 0,700 normalizzato. Grafo semplice non orientato, distanze in archi. Grado, betweenness e closeness. Louvain, risoluzione 1, seed 42. | Privilegiare evidenza fisica, distinguere connettività locale e ruolo di ponte. Verificare in 1.4 i campi reali della release. L’appartenenza a un complesso non garantisce legame diretto. |
| 5.6–5.7 | Tabulare i 26 geni e preparare comunque la rete separata di base come controllo descrittivo. | La traccia non quantifica «too few». Eseguire sempre la versione senza vicini copre il caso obbligatorio senza introdurre una soglia arbitraria. |
| 6.1–7.3 | Sarcopenia e diabete, associazioni umane curate con identica regola DisGeNET. Target umani DrugBank. Riferimento fisico umano fisso per tutte le distanze. | Evitare selezioni basate su distanze favorevoli. Confermare in 1.4 ID, campi e filtri esatti prima di osservare gli esiti. |

**Regola di mapping trasversale** — Conservare ID originali e canonici, fonte, release, specie, stato e motivo delle esclusioni. Usare mapping univoci verificati, risolvere alias documentabili, escludere ambiguità residue dall’analisi interessata. Deduplicare le stesse entità. Per la GSEA preferire direttamente ID Ensembl gene univoci e adattare i gene set. Per STRING contare separatamente geni e nodi proteici. Per ciascun insieme riportare numeratore, denominatore, perdite e sovrapposizioni. Nessun recupero di geni in graduatoria per compensare perdite. Se un errore sistematico di versione o namespace è plausibile, sospendere il ramo e verificare prima di interpretare.

**Checkpoint 1** — Scheda scientifica, quattro coppie valide, ambiente, prove di accesso e registro datato. Specificare i permessi mancanti e i rami sospesi. Bloccare la DEA fino alla definizione delle regole primarie. Una licenza DrugBank pendente non impedisce il QC. Richiesti controllo del confondimento, modello identificabile, filtro STRING riproducibile convenzione di separazione di 6.4 e piano del nullo di 7.4 per i rispettivi rami.

## Fase 2 — Acquisizione e quantificazione RNA-seq

- **2.1** Acquisire FASTQ delle run verificate in 1.3. Controllare integrità, mate, completezza e associazione ai campioni. Conservare il registro.
- **2.2** 2.2.1 FastQC. 2.2.2 MultiQC. 2.2.3 Valutare qualità, adattatori, duplicazione e anomalie tra librerie. 2.2.4 Motivare l’eventuale intervento tecnico.
- **2.3** Trimming solo se giustificato da problemi correggibili, con QC prima/dopo e conservazione dei grezzi.
- **2.4** 2.4.1 Scegliere una release recente umana GRCh38. 2.4.2 Acquisire FASTA e annotazioni della stessa release. 2.4.3 Preparare e registrare indice Salmon, parametri e checksum.
- **2.5** Quantificare con Salmon gli otto campioni. Confrontare per ogni campione orientamento e layout inferiti da Salmon (`-l A`) con i metadati disponibili. Risolvere le incongruenze prima di aggregare. Verificare log, tassi di mapping e anomalie. Indagare problemi tecnici prima di escludere campioni.
- **2.6** 2.6.1 Derivare tx2gene dalla medesima annotazione. 2.6.2 Usare `tximport` con `countsFromAbundance="no"` e `DESeqDataSetFromTximport`. Lasciare a DESeq2 la correzione per lunghezza media effettiva per gene e campione, senza scaling per lunghezza o offset manuali aggiuntivi. 2.6.3 Verificare conteggi stimati, correzione per lunghezze, ordine e ID. Quantificare trascritti e abbondanza persi nel mapping. Evitare TPM come conteggi grezzi.

**Checkpoint 2** — Otto quantificazioni valide e quattro coppie complete. Risolvere discrepanze tra riferimento e tx2gene. Se una coppia risulta irrecuperabile, richiedere indicazioni prima di modificare il disegno.

## Fase 3 — Differential Expression Analysis

- **3.1** Convalidare il protocollo di fase 1. 3.1.1 Verificare DESeq2 e versione. 3.1.2 Controllare appaiamento, rango pieno e contrasto. 3.1.3 Applicare il filtro. 3.1.4 Verificare soglie, BH e gestione degli NA.
- **3.2** PCA su dati trasformati, identificando soggetto e condizione. Eventuale heatmap. Verificare anomalie tecniche senza scartare campioni in base alla separazione visiva.
- **3.3** Eseguire il test. Conservare tabella completa con ID, espressione media, log2FC, errore standard, Wald, p, padj ed esclusioni. Verificare il segno post/pre. Affiancare ai log2FC originali le stime stabilizzate con `lfcShrink` e `apeglm` sul coefficiente post rispetto a pre per grafici e interpretazione. Etichettare le due stime. Conservare log2FC originali per segni e tabella obbligatoria, test Wald originale per R e criteri invariati per D e M.
- **3.4** 3.4.1 Volcano con soglie dichiarate e gestione di NA e valori numericamente nulli. 3.4.2 Tabella dei primi min(20, numero DEG) con ID, log2FC e padj. Con zero DEG riportare zero e intestazioni. Eventuale top 20 dei testati separata e chiaramente etichettata. 3.4.3 Conteggi up/down per segno. 3.4.4 Verifica della PCA. 3.4.5 Discussione della distribuzione e riconciliazione dei conteggi.
- **3.5** Esportare D, insieme completo dei DEG significativi, e R, ranking direzionale dei geni con test valido, p e Wald finiti e ID utilizzabile. Un padj mancante per solo filtraggio indipendente non esclude un test valido da R. Escludere test invalidi e documentare perdite, duplicati e parità. Conservare il mapping.

**Checkpoint 3** — D e R distinti e verificati. Zero DEG è un esito possibile. Con D vuoto proseguire con GSEA se fattibile, verifica dei 26, rete separata e preparazione delle fonti. Segnalare al docente l’impossibilità di caratterizzare il modulo primario e concordare un’eventuale alternativa esplorativa. Vietato promuovere geni non significativi a DEG.

## Fase 4 — Functional enrichment e confronto con il paper

- **4.1** Verificare R contro il protocollo già definito. Documentare copertura e gene set ammessi. ORA solo complementare, se prevista prima dei risultati, con universo dei geni eleggibili alla selezione e annotabili, gruppi up/down distinti e correzione esplicita.
- **4.2** Eseguire GSEA. Produrre tabelle complete, NES, p, padj, leading edge e grafici. Distinguere assenza di termini significativi da analisi impossibile per ranking degenere o nessun set ammissibile.
- **4.3** Interpretare direzione e contributori principali, distinguendo segnale trascrizionale e possibili variazioni nella composizione delle PBMC.
- **4.4** Confrontare DEA ed enrichment con Figura 1 e Tabella 3. Esplicitare differenze di numerosità, quantificazione Salmon rispetto a STAR/featureCounts, annotazione, filtri e strumenti. Confrontare solo contrasti pertinenti. Una singola sessione non dimostra benefici cronici. Confrontare quantità e direzione dei DEG, temi funzionali e geni contributori. Il segno del NES descrive la posizione nel ranking e non equivale allo stato di attivazione predetto da IPA. Separare i pathway senza equivalente GO dalle discordanze biologiche.

**Checkpoint 4** — Parte 1 documentata con tutti gli output, discrepanze motivate e limiti. Eventuali obblighi non eseguibili restano visibili.

## Fase 5 — Exercise-response module e rete fisica · A

**5.1 · A.1.** Applicare a D la regola dei primi 200. Chiamare M il modulo selezionato prima del mapping. Conservare segno, log2FC e padj. Con 1–199 DEG usare tutti i significativi. Discutere se prevale la downregulation e come cambia la composizione rispetto a D. La tendenza pubblicata non è un vincolo sui risultati.

**5.2 · A.2.** 5.2.1 Mappare M. 5.2.2 Verificare tipo di rete, evidenze e soglia preregistrati. 5.2.3 Acquisire le interazioni fisiche della release scelta. 5.2.4 Costruire il grafo indotto sui nodi mappati di M, includendo isolati e attributi di espressione, senza primi vicini. 5.2.5 Elencare dimensioni delle componenti e identificare la maggiore (LCC). A parità scegliere la componente con sequenza ordinata di ID lessicograficamente minore e riportare le altre. Contare geni iniziali, mappati, incidenti ad archi e trattenuti nella LCC.

**5.3 · Centralità.** Sulla LCC riportare grado, betweenness e closeness. Top 10 per grado, poi betweenness decrescente e ID crescente, con parità evidenziate. Mostrare tutti se meno di dieci. Senza archi riportare isolati e grado zero, senza classificare un hub. Per uno o due nodi evitare normalizzazioni con denominatore nullo e distinguere valori costanti da valori indefiniti.

**5.4 · A.3.** 5.4.1 Confermare Louvain per la partizione basata su modularità, discutendo il limite di risoluzione. 5.4.2 Applicare alla LCC con archi. 5.4.3 Valutare modularità, dimensioni e partizioni banali. 5.4.4 Produrre tabella nodo–comunità e figura. Nessun arco implica nessuna partizione informativa. Una sola comunità non consente confronti tra cluster. Facoltativamente verificare la stabilità su più seed, mantenendo la partizione primaria.

**5.5 · Comunità e funzioni.** Incrociare geni dei cluster con i leading edge dei termini significativi di 4.2, riportando intersezioni e denominatori. Descrivere anche assenza di riscontri o confronto impossibile. La sovrapposizione descrittiva non costituisce un nuovo test di enrichment.

**5.6 · A.4.** Usare come C i 26 geni elencati nell’assignment, p. 3. Una riga per gene, con alias e status di test. Contare prima **C ∩ D** su 26, poi 5.6.1 presenza in M e mapping, 5.6.2 presenza nella LCC, 5.6.3 comunità, 5.6.4 centralità e rango relativo, 5.6.5 coesione o dispersione secondo archi interni, componenti e distribuzione tra cluster. Distinguere assenza di significatività, taglio ai primi 200, ID irrisolto ed esclusione dalla LCC. Un nodo fuori LCC non è automaticamente periferico. Il sottocampione anziano da solo non verifica la conservazione tra età.

**5.7 · Sottografo separato.** L’obbligo scatta se pochi geni di C appartengono a D. Per prudenza la v1.3 prevede sempre il grafo indotto sui 26 mappabili, anche con D vuoto. Riportare copertura, isolati, componenti, archi e interpretazione. Se il grafo ha almeno due componenti, inclusi gli isolati, cercare tutti i nodi esterni a C adiacenti con la stessa soglia fisica ad almeno due geni di C in componenti originali diverse. Se esistono, includerli tutti in una seconda vista con gli archi verso C, senza iterare né aggiungere archi tra vicini. Altrimenti riportare che non esistono ponti di questo tipo. Documentare regola, numero e ruolo dei nodi aggiunti. Tenerli fuori da C, M e dalle relative statistiche.

**Checkpoint 5** — Rendiconto A.1–A.4, tabella dei 26, perdite e casi limite. Se M esiste ma la sua rete è priva di archi, proseguire comunque con B e C quando il riferimento esteso lo permette. Se M è vuoto, 5.7 non lo sostituisce.

## Fase 6 — Disease modules e network separation · B

**6.1 · Condizione clinica.** Confermare la sarcopenia con il passaggio del paper che collega stress ossidativo, telomeri nelle PBMC e indicatori di invecchiamento. Registrare la voce esatta e l’ID verificato in DisGeNET prima delle distanze. Verificare il controllo Diabetes Mellitus, C0011849. Se la voce manca o è ambigua, sospendere la scelta e documentare il problema.

**6.2 · Moduli clinici.** Estrarre per entrambe le condizioni tutte le associazioni gene–malattia umane curate secondo il filtro comune verificato in 1.4. Registrare release, evidenze, eventuali limiti di esportazione, deduplicazione, ID e numerosità prima e dopo il mapping. Un export troncato non vale come insieme completo.

**6.3 · Rete comune per B e C.** **6.3a** Congelare l’interattoma fisico umano della stessa release e con gli stessi filtri di 5.2, indipendente dalle liste di interesse. Fissare come spazio delle distanze la sua componente maggiore G, con la stessa regola per le parità. Ammettere intermedi in G. Verificare che il grafo di 5.2 coincida con il sottografo indotto da M mappato sul riferimento prima della restrizione a G, mantenendo traccia degli isolati. Distinguere il grado nella LCC di M, usato per la centralità, dal grado in G, usato per il nullo. Discutere come intensità di studio delle proteine, copertura delle annotazioni, hub e soglia STRING influenzino connettività e selezione dei nodi. Archiviare identificativo della rete, checksum, nodi, archi e componenti. **6.3b** Proiettare su G l’intero M mappato. In 6.4 proiettare separatamente i due moduli clinici. Usare la stessa proiezione dell’esercizio per entrambi i confronti e per i farmaci. La LCC di 5.2 serve all’analisi A e può essere più piccola.

Per ogni insieme indicare input, mappati, presenti in G, esclusi e frazione coperta. I risultati riguardano le proiezioni. Mai sostituire cammini impossibili con zero o rimuovere coppie di volta in volta. Con copertura parziale esplicitare la selezione indotta. Se il riferimento globale è indisponibile, prima delle distanze formalizzare una variante comune includendo i target di 7.1 già in 6.3. Qualunque modifica a G invalida i calcoli dipendenti di B e C.

**6.4 · Separazione.** Proiettare i due moduli clinici su G. Usare cammini minimi non pesati. La formula generale segue la dispensa § 30.4.2. La convenzione primaria proposta è la *symmetric closest* ponderata per numerosità. Al checkpoint 1 verificare eventuali istruzioni pratiche del docente e registrare la convenzione definitiva prima di esaminare le distanze.

- **6.4.1** Per ciascun nodo di X trovare la distanza minima a Y e viceversa. Sommare le due serie di minimi e dividere per |X| + |Y| per ottenere dXY. I nodi condivisi contribuiscono con zero in entrambe le direzioni.
- **6.4.2** Per dXX calcolare, per ogni nodo di X, la distanza minima a un altro nodo di X, escludendo sé stesso, quindi mediare sui nodi. Procedere analogamente per dYY.
- **6.4.3** Calcolare **sXY = dXY − (dXX + dYY)/2** per esercizio–sarcopenia ed esercizio–diabete. Riportare i tre termini, coperture e intersezioni. Con un insieme vuoto dXY e sXY sono indefiniti. Un singoletto rende indefinita la propria distanza interna e quindi sXY. Una coppia irraggiungibile dentro G indica un errore da risolvere.
- **6.4.4** Sensibilità facoltativa *all-pairs*. Ricalcolare tutti e tre i termini usando il prodotto cartesiano tra insiemi, inclusi gli zeri condivisi, e le coppie distinte entro ciascun insieme. Confrontare l’ordine delle due separazioni senza scegliere la convenzione in funzione dell’esito.

**6.5 · Interpretazione.** Una separazione minore indica maggiore vicinanza relativa secondo questa misura. Rispondere anche in caso di parità o confronto non stimabile. Discutere obbligatoriamente dimensione dei moduli, perdite, nodi condivisi, hub e limiti causali. Un’analisi aggiuntiva di sensibilità alle dimensioni o alla soglia STRING è facoltativa e va distinta dalla discussione obbligatoria. Se si prevedono moduli sbilanciati, definire prima delle distanze un confronto supplementare a numerosità comparabile.

**Checkpoint 6** — Due moduli tracciabili, G identificabile, tabella delle due separazioni con copertura, confronto e limiti oppure motivazione puntuale delle quantità non stimabili.

## Fase 7 — Drug–module proximity · C

**7.1 · Target DrugBank.** Preparabile in parallelo a 6.1–6.2 dopo 1.4. Estrarre target proteici umani annotati nella categoria target. Non includere voci classificate solo come enzimi metabolici, carrier o trasportatori. Conservare ID, fonte, specie, azione se disponibile, mapping e perdite. Verificare ogni record anche se nessun target è utilizzabile.

| Farmaco | DrugBank | Ruolo indicato dalla traccia |
|---|---|---|
| Propranolol | DB00571 | Blocco β-adrenergico |
| Tocilizumab | DB06273 | Antagonismo del recettore IL-6 |
| Sirolimus | DB00877 | Inibizione di mTOR |
| Metformin | DB00331 | Asse AMPK, candidato mimetico |
| Omeprazole | DB00338 | Controllo negativo |

**7.2 · Integrazione.** Dopo 6.3b e 7.1 estendere la rappresentazione dei moduli con i target proiettati su G. Usare le interazioni già presenti nel riferimento. Non aggiungere archi farmaco–proteina ai cammini PPI. Verificare che l’identificativo di G sia invariato. Quantificare target totali, mappati e raggiungibili per ciascun farmaco.

**7.3 · Prossimità.** Per ogni target in G calcolare la distanza minima a un nodo del modulo di esercizio in G, quindi fare la media sui target del farmaco (dispensa § 30.4.3). Conservare distanze individuali e cinque righe riepilogative. Un solo target o un solo nodo del modulo bastano. Insieme vuoto da un lato implica valore non stimabile. Un target nel modulo ha distanza zero. Una copertura incompleta limita il confronto.

**7.4 · Modello nullo, analisi primaria (dispensa §§ 30.4.3–30.5.1).** Fissare al checkpoint 1 seed, numero di repliche valide (almeno 1.000 per farmaco), classi di grado e criteri di bilanciamento.

- Estrarre indipendentemente da G un insieme di target e un modulo casuale per replica. Riprodurre per ciascun lato la numerosità osservata dopo proiezione e i conteggi per classe di grado, con campionamento uniforme senza reinserimento entro ciascun insieme. Consentire sovrapposizioni casuali tra insiemi senza imporre né escludere l’intersezione osservata.
- Usare il grado in G. Documentare limiti delle classi, numerosità dei candidati e gestione delle classi rare. Confrontare distribuzioni dei gradi effettivi osservati e simulati per entrambi i lati, inclusi gli hub. Registrare sovrapposizioni, variabilità e repliche valide. Se il bilanciamento fallisce, motivare la mancata stima.
- Applicare 7.3 a ogni coppia casuale, inclusi gli zeri. Riportare media, deviazione standard e Z = (osservato − media)/deviazione standard. Con nullo invalido o deviazione nulla lasciare Z indefinito e descrivere le sole distanze osservate.

**7.5 · Comunità.** Collegare i target di 7.2 ai cluster di 5.4 tramite sovrapposizioni e distanze su G dai membri di ciascun cluster. Segnalare ex aequo, dimensioni e nodi privi di comunità. Se la partizione è banale o assente, spiegare il limite. Nessuna attribuzione di attività biologica per sola vicinanza.

**7.6 · Nucleo conservato, facoltativo.** Ripetere 7.3 su C proiettato su G, senza primi vicini aggiunti. Esplicitare copertura e diversa dimensione rispetto a M.

**7.7 · Interpretazione.** Confrontare i cinque farmaci, incluso il controllo negativo. Discutere esplicitamente come propranolol e tocilizumab possano risultare vicini pur antagonizzando la risposta fisiologica. La topologia da sola non determina verso, efficacia, causalità o capacità di mimare l’esercizio.

**Checkpoint 7** — Cinque record rendicontati, distanze e Z-score o motivazione della non stimabilità, confronto tra cluster ove possibile, limiti e direzione discussi. Verificare identità di G e del modulo proiettato con 6.3b e, se disponibile, 6.4.

## Fase 8 — Integrazione, verifica e preparazione all’esame

- **8.1** Integrare DEA, enrichment, nucleo, comunità, malattie e farmaci. **Discussione obbligatoria della dimensione** lungo la sequenza quattro coppie → DEG → modulo → nodi mappati → LCC e proiezione su G. Spiegare effetti su stabilità dei ranking, frammentazione, capacità di individuare comunità, separazione e probabilità di trovare un vicino. Distinguere ridotta potenza, perdite tecniche e assenza di evidenza. Confrontare con i 1.026 geni indicati dalla traccia senza usarli come obiettivo.
- **8.2** Verificare la riproducibilità in ambiente pulito. Ricondurre figure e tabelle a input, versione, comandi, seed e parametri. Controllare identità dei campioni, somme up/down, intersezioni dei 26, dimensioni e checksum della rete. Distribuire solo contenuti autorizzati, con istruzioni per riottenere le altre risorse.
- **8.3** Predisporre relazione e repository come formato proposto, da confermare secondo le indicazioni dei docenti. Matrice requisito → evidenza → posizione nel report → eventuale limite. Separare analisi primarie, supplementari e deroghe concordate.
- **8.4** 8.4.1 Ripasso bioinformatico. 8.4.2 Ripasso di network science. 8.4.3 Revisione del codice, incluse parti assistite da IA, ipotesi e scelte. 8.4.4 Simulazione orale anche su teoria esterna all’elaborato.
- **8.5** Verificare la consegna, inviare solo con autorizzazione, registrare feedback e revisioni. La discussione orale segue il superamento dello scritto secondo AboutTheExam.

**Checkpoint 8** — Ogni requisito deve avere evidenza o una limitazione esplicita con eventuale soluzione concordata. Nessun ramo bloccato può essere presentato come completato. La consegna e le eventuali revisioni restano future.
