<template>
  <div class="site-wrap pt-[clamp(40px,6vw,80px)] pb-[clamp(72px,8vw,96px)]">
    <p class="text-muted mb-6 text-[14px]">
      <a href="/" class="ul">← Back to the simulator</a>
    </p>
    <article class="how flex flex-col">
      <h1 class="h2">Validation, sensitivity and limitations</h1>
      <p>
        How far to trust each number: agreement with reference implementations,
        comparison with published measurements, which predictions rest on
        assumed constants, and what is not modelled.
      </p>
      <h3 id="benchmarks">Thermodynamics benchmarks</h3>
      <p>
        Errors of this implementation against reference implementations of the
        same published models. Every number in this table is recomputed by the
        test suite from reference data generated with Primer3 and Biopython, so
        the page cannot claim more than the code delivers. Agreement with
        Primer3 shows the parameters and algorithm are implemented correctly. It
        is <em>not</em> agreement with experiment; for that, see the comparison
        with {{ MEASURED_TM_BENCHMARK.n }} measured melting temperatures under
        <a href="/validation" class="ul">Validation against published data</a>.
      </p>
      <div class="table-wrap">
        <table>
          <thead>
            <tr>
              <th scope="col">Quantity</th>
              <th scope="col">Reference</th>
              <th scope="col">n</th>
              <th scope="col">Mean abs. error</th>
              <th scope="col">Median</th>
              <th scope="col">90th pct.</th>
              <th scope="col">Max</th>
            </tr>
          </thead>
          <tbody>
            <tr v-for="b in BENCHMARKS" :key="b.id">
              <th scope="row">
                {{ b.label }} <span class="text-muted">({{ b.unit }})</span>
              </th>
              <td>
                <a
                  v-if="b.doi"
                  :href="`https://doi.org/${b.doi}`"
                  class="cite"
                  target="_blank"
                  rel="noopener"
                  >{{ b.reference }}</a
                ><template v-else>{{ b.reference }}</template>
              </td>
              <td>{{ b.n }}</td>
              <td>{{ benchFmt(b.mae) }}</td>
              <td>{{ benchFmt(b.median) }}</td>
              <td>{{ benchFmt(b.p90) }}</td>
              <td>{{ benchFmt(b.max) }}</td>
            </tr>
          </tbody>
        </table>
      </div>
      <p>
        Hairpin ΔG is compared on the {{ HAIRPIN_DETECTION.both }} of
        {{ HAIRPIN_DETECTION.primers }} primers where both tools find a hairpin.
        Primer3 also reports {{ HAIRPIN_DETECTION.primer3OnlyPositiveDG }}
        structures with ΔG &gt; 0, which we count as no hairpin, and we report
        {{ HAIRPIN_DETECTION.oursOnly }} weak one (ΔG ≈
        {{ HAIRPIN_DETECTION.oursOnlyMaxDG.toFixed(1) }} kcal/mol) that Primer3
        does not, so the two agree on which primers form a stable hairpin (their
        ΔG still differs by up to
        {{ dimerRow("hairpinDG").max.toFixed(1) }} kcal/mol). Of the
        {{ HAIRPIN_DETECTION.both }} shared hairpins,
        {{ HAIRPIN_DETECTION.exact }} have identical ΔG and
        {{ HAIRPIN_DETECTION.saltStepQuirk }} differ by exactly one salt step
        (when the 3'-terminal base pairs, thal applies one salt correction fewer
        than there are stacks). The other {{ HAIRPIN_DETECTION.other }} differ
        for other reasons; in the cases we inspected, thal had reported a
        different fold (it chooses the structure with the highest Tm, we the
        lowest ΔG), and the end-scoring difference described above also
        contributes. Self- and cross-dimers are on average {{ dimerBias }} and
        {{ dimerRow("heterodimerDG").bias.toFixed(2) }} kcal/mol less stable
        than Primer3's (median
        {{ dimerRow("homodimerDG").median.toFixed(2) }} and
        {{ dimerRow("heterodimerDG").median.toFixed(2) }}), for two reasons.
        Where both strands overhang a duplex end,
        <a
          href="https://doi.org/10.1146/annurev.biophys.32.110601.141800"
          class="cite"
          target="_blank"
          rel="noopener"
          >SantaLucia &amp; Hicks</a
        >
        prescribe one terminal mismatch, while Primer3's thal also allows the
        two dangling ends summed, which is usually more stable. And two copies
        of one primer pairing over a self-complementary core form a symmetric
        complex, which costs R·T·ln 2 = 0.43 kcal/mol (SantaLucia 1998); thal
        leaves that out. Scoring ends Primer3's way, the cross-dimer median
        difference drops to
        {{ DIMER_END_RULE.heterodimerDG.median.toFixed(2) }} kcal/mol and the
        self-dimer median to {{ DIMER_END_RULE.homodimerDG.median.toFixed(2) }},
        the symmetry term ({{ DIMER_END_RULE.homodimerSymmetryOnly }} of
        {{ DIMER_END_RULE.homodimerDG.n }} self-dimers differ by exactly that).
        The small negative cross-dimer bias that remains ({{
          DIMER_END_RULE.heterodimerDG.bias.toFixed(2)
        }}) is probably Primer3 reporting the structure with the highest Tm
        where we report the lowest ΔG; we have not tested that. We keep the
        published rules (plus the dangle assumption for pairable ends above).
      </p>


      <h3 id="sensitivity">Which numbers to trust: sensitivity</h3>
      <p>
        Several constants of the kinetics have never been measured under PCR
        conditions and are assumed. A Morris elementary-effects screen (<a
          href="https://doi.org/10.1080/00401706.1991.10484804"
          class="cite"
          target="_blank"
          rel="noopener"
          >Morris 1991</a
        >) varies all of them over plausible ranges and measures how far each
        output moves (μ*, the mean absolute change over a constant's whole
        range). Under standard conditions the predictions are robust: no
        constant moves the Cq of a standard qPCR by more than
        {{ sensCqMax.toFixed(1) }} cycles. Four responses are not: each is
        dominated by one assumed constant, so the simulator shows their
        direction correctly but not their size, and its warnings say so.
      </p>
      <div class="table-wrap">
        <table>
          <thead>
            <tr>
              <th scope="col">Response</th>
              <th scope="col">Dominated by</th>
              <th scope="col">μ* (cycles)</th>
            </tr>
          </thead>
          <tbody>
            <tr v-for="r in sensDominant" :key="r.label">
              <th scope="row">{{ r.label }}</th>
              <td>{{ r.param }}</td>
              <td>{{ r.mu.toFixed(1) }}</td>
            </tr>
          </tbody>
        </table>
      </div>

      <h3 id="validation">Validation against published data</h3>
      <p>
        The model was run against published measurements. The qPCR data come
        from the datasets compiled in the R package qpcR (<a
          href="https://doi.org/10.1093/bioinformatics/btn227"
          class="cite"
          target="_blank"
          rel="noopener"
          >Ritz &amp; Spiess 2008</a
        >). Their primer and template sequences are not part of the data, so
        these tests check behaviour that should not depend much on sequence. The
        model needs some assay to run, so every series uses the built-in ACTB
        example as a stand-in scaffold; a different stand-in would shift the
        numbers somewhat. All curves are processed with one fixed recipe:
        baseline = median of cycles 2–6, threshold = 10 % of the median plateau
        of the most concentrated dilution. Every number below is recomputed by
        the test suite, which runs before each build; the whole-genome rows need
        ~75 MB of sequences, so the build checks the same solver on synthetic
        genomes and the full table is rechecked on request.
      </p>

      <p>
        <strong>Low-copy noise</strong> (<a
          href="https://doi.org/10.1016/j.ymeth.2012.08.011"
          class="cite"
          target="_blank"
          rel="noopener"
          >Ruijter et al. 2013</a
        >; MYCN,
        {{ Math.min(...LOW_COPY_BENCHMARK.map((r) => r.replicates)) }}–{{
          Math.max(...LOW_COPY_BENCHMARK.map((r) => r.replicates))
        }}
        replicates per level). The Monte Carlo model is run at the same nominal
        copy numbers, with nothing fitted to these data. Two reference columns:
        Poisson sampling alone (the SD of log₂ k for k copies drawn from a
        Poisson distribution, no amplification model; log₂ assumes perfect
        doubling, so at 90 % efficiency it would read about
        {{ ((Math.log(2) / Math.log(1.9) - 1) * 100).toFixed(0) }} % higher),
        and the model plus one constant technical SD added in quadrature, taken
        from the 15 000-copy level where sampling noise is negligible (one
        fitted number). The observed SD carries a 95 % χ² interval, which
        assumes normally distributed Cq; at 15 copies Cq is skewed
        (log-Poisson), so that interval is somewhat optimistic. † The 15
        000-copy row is where the technical SD comes from, so it matches by
        construction.
      </p>
      <div class="table-wrap">
        <table>
          <thead>
            <tr>
              <th scope="col">Copies</th>
              <th scope="col">Replicates</th>
              <th scope="col">Observed Cq SD (95 % CI)</th>
              <th scope="col">Poisson only</th>
              <th scope="col">Model</th>
              <th scope="col">Model + technical</th>
            </tr>
          </thead>
          <tbody>
            <tr v-for="r in LOW_COPY_BENCHMARK" :key="r.copies">
              <th scope="row">{{ r.copies.toLocaleString("en") }}</th>
              <td>{{ r.replicates }}</td>
              <td>
                {{ r.observedSd.toFixed(2) }} ({{
                  r.observedSdLo.toFixed(2)
                }}–{{ r.observedSdHi.toFixed(2) }})
              </td>
              <td>{{ r.poissonSd.toFixed(2) }}</td>
              <td>{{ r.predictedSd.toFixed(2) }}</td>
              <td>
                {{ r.withTechnicalSd.toFixed(2)
                }}<span v-if="r.copies === 15000" title="calibration point"
                  >†</span
                >
              </td>
            </tr>
          </tbody>
        </table>
      </div>
      <p>
        At 15 copies the model's
        {{ LOW_COPY_BENCHMARK[0]!.predictedSd.toFixed(2) }} cycles sits inside
        the observed interval, but Poisson sampling alone already gives
        {{ LOW_COPY_BENCHMARK[0]!.poissonSd.toFixed(2) }}: the branching process
        adds only a few hundredths of a cycle, so this row is mostly a check of
        the sampling arithmetic, not evidence for the amplification model. From
        ~150 copies the observed spread levels off at {{ lowCopyFloor[0] }}–{{
          lowCopyFloor[1]
        }}
        cycles, which is pipetting and instrument noise. With that noise added
        the 15- and 150-copy rows fit, while the 1 500-copy row (observed
        {{ LOW_COPY_BENCHMARK[2]!.observedSd.toFixed(2) }}) is noisier than a
        constant technical SD explains. The copy numbers are nominal values from
        a dilution series, not counted, so a few-fold error in them would shift
        the low-copy rows noticeably. The simulator's Monte Carlo adds this
        technical noise ({{ TECHNICAL_SD_CQ }} cycles SD, the 15 000-copy value)
        to every detected replicate, so its spread does not fall to zero at
        high input. Data note: in qpcR's copy of this dataset the
        copy-number labels run opposite to the curves (the "15" curves rise
        first and vary least); copy numbers were assigned by Cq order.
      </p>

      <p>
        <strong>Predicting a dilution series.</strong> Four assay parameters
        (input copies, polymerase capacity, intrinsic efficiency and the
        fluorescence scale) are fitted to the most concentrated dilution only.
        The Cq of every other dilution is then predicted from the dilution
        factor. The model's one free global constant, the strength of product
        re-annealing, was set by leave-one-dataset-out: for each series, the
        value that did best on the other three was chosen, and every fold chose
        the same value ({{ COMPETITION_CALIBRATION.folds[0].chosen }}), so the
        model column is a held-out prediction. MAK2
        (<a
          href="https://doi.org/10.1371/journal.pone.0012355"
          class="cite"
          target="_blank"
          rel="noopener"
          >Boggy &amp; Woolf 2010</a
        >), a published single-curve mechanistic model, is fitted to the same
        top curve and run at each lower input: it gets exactly the information
        the model gets. Baselines extrapolate from the same top Cq,
        <code>Cq<sub>top</sub> + i·log(d)/log(1+E)</code>, with E taken from the
        top curve's log-linear phase (single-curve efficiency), or simply
        assumed to be 100 % or 90 %. A leave-one-out standard curve, fitted to
        every other dilution, shows what a real standard curve achieves. It is a
        reference, not a ceiling: a fixed 90 % does as well or better on some
        series, because these assays happen to run near 90 %. Errors are mean
        absolute Cq errors in cycles; shape is the RMS deviation of predicted
        from observed curves.
      </p>
      <div class="table-wrap">
        <table>
          <thead>
            <tr>
              <th scope="col">Dataset</th>
              <th scope="col">Dilutions</th>
              <th scope="col">Model</th>
              <th scope="col">MAK2</th>
              <th scope="col">Single-curve E</th>
              <th scope="col">E = 100 %</th>
              <th scope="col">E = 90 %</th>
              <th scope="col">Standard curve (LOO)</th>
              <th scope="col">Shape (% of plateau)</th>
            </tr>
          </thead>
          <tbody>
            <tr v-for="r in DILUTION_BENCHMARK" :key="r.dataset">
              <th scope="row">
                <a
                  :href="`https://doi.org/${r.doi}`"
                  class="cite"
                  target="_blank"
                  rel="noopener"
                  >{{ r.citation }}</a
                >
              </th>
              <td>{{ r.dilutions }} × {{ r.factor }}-fold</td>
              <td>{{ r.modelMae.toFixed(2) }}</td>
              <td>{{ r.mak2Mae.toFixed(2) }}</td>
              <td>{{ r.idealMae.toFixed(2) }}</td>
              <td>{{ r.e100Mae.toFixed(2) }}</td>
              <td>{{ r.e90Mae.toFixed(2) }}</td>
              <td>{{ r.looMae.toFixed(2) }}</td>
              <td>{{ r.shapeRmsePct.toFixed(1) }}</td>
            </tr>
          </tbody>
        </table>
      </div>
      <p>
        The model averages {{ dilutionMeans.model.toFixed(2) }} cycles of error,
        against {{ dilutionMeans.mak2.toFixed(2) }} for MAK2,
        {{ dilutionMeans.ideal.toFixed(2) }} for the single-curve efficiency,
        {{ dilutionMeans.e100.toFixed(2) }} for assuming perfect doubling and
        {{ dilutionMeans.e90.toFixed(2) }} for assuming 90 %. Among methods that
        see only the top curve it is the most accurate, beating MAK2 on
        {{ dilutionMeans.winsMak2 }} of {{ DILUTION_BENCHMARK.length }} series.
        It does not replace a standard curve: a fixed 90 % beats it on
        {{ DILUTION_BENCHMARK.length - dilutionMeans.winsE90 }} of
        {{ DILUTION_BENCHMARK.length }} series, because these assays happen to
        run near 90 %, and a fixed efficiency is only right when it happens to
        be. Each series mean rests on only
        {{ Math.min(...DILUTION_BENCHMARK.map((r) => r.dilutions - 1)) }}–{{
          Math.max(...DILUTION_BENCHMARK.map((r) => r.dilutions - 1))
        }}
        predicted dilutions, and there are four series, so differences of a few
        tenths of a cycle between columns are not meaningful. Use the model to
        explore how conditions change a reaction; when the efficiency is
        unknown, quantification needs a real standard curve, which the last
        column shows is accurate to a few tenths of a cycle.
        <a
          href="https://doi.org/10.1186/1471-2105-9-95"
          class="cite"
          target="_blank"
          rel="noopener"
          >Batsch et al. (2008)</a
        >
        SYBR series were excluded: their Cq steps (~1 cycle per annotated 4-fold
        dilution) imply efficiencies above 200 %, so the annotation does not
        describe the curves. That exclusion was decided after looking at the
        data. The single-curve efficiency here uses a 3–30 % of plateau window;
        the simulator's own qPCR panel uses a LinRegPCR-style window, so the two
        efficiencies are not interchangeable.
      </p>

      <p class="bench">
        <strong>Long-DNA melting:</strong> the melt model's absorbance midpoint
        matches
        <a
          href="https://doi.org/10.1016/s0022-2836(62)80066-7"
          class="cite"
          target="_blank"
          rel="noopener"
          >Marmur &amp; Doty's (1962)</a
        >
        relation for genomic DNA within {{ MELT_BENCHMARK.mae.toFixed(2) }} °C
        on average (max {{ MELT_BENCHMARK.max.toFixed(2) }} °C) at five GC
        levels from 30 to 70 %. That check was used to choose the anchoring, so
        it is a consistency check, not an independent test.
      </p>

      <p>
        <strong>Whole-genome melting.</strong> The melt model run on complete
        genome sequences from NCBI, against measured melting temperatures
        compiled by
        <a
          href="https://doi.org/10.1371/journal.pone.0012433"
          class="cite"
          target="_blank"
          rel="noopener"
          >Khandelwal &amp; Bhyravabhotla (2010)</a
        >
        from
        <a
          href="https://doi.org/10.1128/jb.101.2.333-338.1970"
          class="cite"
          target="_blank"
          rel="noopener"
          >Mandel et al. (1970)</a
        >,
        <a
          href="https://doi.org/10.1099/00221287-128-12-2945"
          class="cite"
          target="_blank"
          rel="noopener"
          >Owen &amp; Jackman (1982)</a
        >,
        <a
          href="https://doi.org/10.1002/bip.360260706"
          class="cite"
          target="_blank"
          rel="noopener"
          >Blake (1987)</a
        >, Ussery (2001) and
        <a
          href="https://doi.org/10.1002/bip.360030207"
          class="cite"
          target="_blank"
          rel="noopener"
          >Schildkraut &amp; Lifson (1965)</a
        >. Na⁺ only.
      </p>
      <div class="table-wrap">
        <table>
          <thead>
            <tr>
              <th scope="col">Set</th>
              <th scope="col">n</th>
              <th scope="col">Range</th>
              <th scope="col">Mean abs. error</th>
              <th scope="col">Max</th>
              <th scope="col">Bias</th>
            </tr>
          </thead>
          <tbody>
            <tr>
              <th scope="row">
                Other genomes ({{ GENOME_TM_NOTES.organisms }} organisms)
              </th>
              <td>{{ GENOME_TM_BENCHMARK.genomes.n }}</td>
              <td>
                {{ GENOME_TM_BENCHMARK.genomes.gcRange }},
                {{ GENOME_TM_BENCHMARK.genomes.naRange }}
              </td>
              <td>{{ GENOME_TM_BENCHMARK.genomes.mae.toFixed(2) }} °C</td>
              <td>{{ GENOME_TM_BENCHMARK.genomes.max.toFixed(2) }} °C</td>
              <td>{{ signed(GENOME_TM_BENCHMARK.genomes.bias) }} °C</td>
            </tr>
            <tr>
              <th scope="row"><em>E. coli</em> at several salts</th>
              <td>{{ GENOME_TM_BENCHMARK.ecoli.n }}</td>
              <td>{{ GENOME_TM_BENCHMARK.ecoli.naRange }}</td>
              <td>{{ GENOME_TM_BENCHMARK.ecoli.mae.toFixed(2) }} °C</td>
              <td>{{ GENOME_TM_BENCHMARK.ecoli.max.toFixed(2) }} °C</td>
              <td>{{ signed(GENOME_TM_BENCHMARK.ecoli.bias) }} °C</td>
            </tr>
          </tbody>
        </table>
      </div>
      <p>
        Across {{ GENOME_TM_BENCHMARK.genomes.n }} measurements of
        {{ GENOME_TM_NOTES.organisms }} organisms (several measured at two salt
        levels or by two labs; each genome is one sequenced strain, not
        necessarily the one measured), spanning
        {{ GENOME_TM_BENCHMARK.genomes.gcRange }}, the model's absorbance
        midpoint is within {{ GENOME_TM_BENCHMARK.genomes.mae.toFixed(1) }} °C
        on average. The <em>E. coli</em> salt series is predicted about
        {{ GENOME_TM_BENCHMARK.ecoli.bias.toFixed(1) }} °C too high. That comes
        from the {{ GENOME_TM_NOTES.schildkrautN }} 1965 Schildkraut &amp;
        Lifson measurements (on average
        {{ signed(GENOME_TM_NOTES.schildkrautBias) }} °C); <em>E. coli</em>
        measured by other labs agrees within
        {{ GENOME_TM_NOTES.otherLabsMax.toFixed(1) }} °C, and the labs
        themselves differ by {{ GENOME_TM_NOTES.labGapLowSalt.toFixed(1) }} °C
        ({{ GENOME_TM_NOTES.labGapMatchedSalt.toFixed(1) }} °C after allowing
        for the salt difference) at {{ GENOME_TM_NOTES.labGapLowSaltNa[0] }}–{{
          GENOME_TM_NOTES.labGapLowSaltNa[1]
        }}
        M, so part of the gap is measurement spread. Against that one series the
        model runs
        {{ signed(GENOME_TM_NOTES.schildkrautBias) }} °C high on average (SD
        {{ GENOME_TM_NOTES.schildkrautSd.toFixed(1) }} °C, range
        {{ signed(GENOME_TM_NOTES.schildkrautRange[0]!) }} to
        {{ signed(GENOME_TM_NOTES.schildkrautRange[1]!) }}), with no clear trend
        across all {{ GENOME_TM_NOTES.schildkrautN }} points (slope
        {{ signed(GENOME_TM_NOTES.schildkrautSlope) }} ±
        {{ GENOME_TM_NOTES.schildkrautSlopeSe.toFixed(2) }} °C per decade of
        Na⁺). That depends on the
        {{ GENOME_TM_NOTES.schildkrautSlopeNoTop.top }} M point: without it the
        slope is {{ signed(GENOME_TM_NOTES.schildkrautSlopeNoTop.slope) }} ±
        {{ GENOME_TM_NOTES.schildkrautSlopeNoTop.se.toFixed(2) }}, a clear
        trend. So these data cannot settle the model's salt dependence: an error
        of up to about
        {{ GENOME_TM_NOTES.schildkrautSlopeNoTop.bound.toFixed(1) }} °C per
        decade is possible (95 %, t distribution). The genomic data partly
        overlap the data such polymer relations were fitted on (Schildkraut
        &amp; Lifson's series among them), so this is a consistency check
        against real genomes rather than a fully independent test. Several
        organisms appear more than once and the <em>E. coli</em> rows are one
        organism, so the rows are not independent; with so few organisms no
        interval is given. Reproduce with
        <code>npm run test:genomes</code> after fetching the sequences (~75 MB;
        each is checked against its recorded NCBI version and checksum).
      </p>

      <p>
        <strong>Primer Tm against measured melting temperatures.</strong>
        {{ MEASURED_TM_BENCHMARK.n }} UV-melting measurements of
        {{ MEASURED_TM_BENCHMARK.sequences }} DNA duplexes ({{
          MEASURED_TM_BENCHMARK.lengthRange[0]
        }}–{{ MEASURED_TM_BENCHMARK.lengthRange[1] }} bp) at
        {{ MEASURED_TM_BENCHMARK.naRange[0] }}–{{
          MEASURED_TM_BENCHMARK.naRange[1]
        }}
        M Na⁺, each at its stated strand concentration. They come from the
        tables published with
        <a
          href="https://doi.org/10.1371/journal.pone.0012433"
          class="cite"
          target="_blank"
          rel="noopener"
          >Khandelwal &amp; Bhyravabhotla (2010)</a
        >: the benchmark compiled by
        <a
          href="https://doi.org/10.1093/bioinformatics/bti066"
          class="cite"
          target="_blank"
          rel="noopener"
          >Panjkovich &amp; Melo (2005)</a
        >
        and 15-mers from
        <a
          href="https://doi.org/10.1021/bi034621r"
          class="cite"
          target="_blank"
          rel="noopener"
          >Owczarzy et al. (2004)</a
        >. {{ MEASURED_TM_BENCHMARK.excluded }} measurements of one sequence
        were left out because its stated length does not match its sequence.
      </p>
      <div class="table-wrap">
        <table>
          <thead>
            <tr>
              <th scope="col">Salt model</th>
              <th scope="col">Mean abs. error</th>
              <th scope="col">Median</th>
              <th scope="col">90th pct.</th>
              <th scope="col">Max</th>
              <th scope="col">Bias</th>
            </tr>
          </thead>
          <tbody>
            <tr v-for="r in MEASURED_TM_BENCHMARK.rows" :key="r.id">
              <th scope="row">{{ r.method }}</th>
              <td>{{ r.mae.toFixed(2) }} °C</td>
              <td>{{ r.median.toFixed(2) }} °C</td>
              <td>{{ r.p90.toFixed(2) }} °C</td>
              <td>{{ r.max.toFixed(2) }} °C</td>
              <td>{{ r.bias >= 0 ? "+" : "" }}{{ r.bias.toFixed(2) }} °C</td>
            </tr>
          </tbody>
        </table>
      </div>
      <p>
        Repeated measurements of one duplex at several salts are not
        independent, so the uncertainty is estimated by resampling the
        {{ MEASURED_TM_BENCHMARK.sequences }} sequences (cluster bootstrap):
        mean absolute error
        {{ ciText(MEASURED_TM_BENCHMARK.bootstrap.owczarzy2008.ci) }}
        °C for Owczarzy and
        {{ ciText(MEASURED_TM_BENCHMARK.bootstrap.santalucia1998.ci) }} °C for
        SantaLucia (95 % intervals); weighting each duplex once instead gives
        {{
          MEASURED_TM_BENCHMARK.bootstrap.owczarzy2008.perSequenceMae.toFixed(2)
        }}
        and
        {{
          MEASURED_TM_BENCHMARK.bootstrap.santalucia1998.perSequenceMae.toFixed(
            2,
          )
        }}
        °C. That per-duplex figure is a different quantity, not a contradiction:
        the {{ MEASURED_TM_BENCHMARK.split.independent.n }} duplexes measured
        only once have larger errors and count more when every duplex weighs the
        same. The SantaLucia salt term is better on these Na⁺-only data by
        {{ ciText(MEASURED_TM_BENCHMARK.bootstrap.difference) }} °C, a real
        difference. The default (Owczarzy) model predicts about
        {{ MEASURED_TM_BENCHMARK.rows[0]!.bias.toFixed(1) }} °C too high on
        average over all rows, a figure set mostly by the design data. The bias
        is already present near 1 M Na⁺, where both salt models make almost no
        correction ({{
          signed(MEASURED_TM_BENCHMARK.biasAt1M.owczarzy2008)
        }}
        and {{ signed(MEASURED_TM_BENCHMARK.biasAt1M.santalucia1998) }} °C
        there), so it comes from the nearest-neighbour parameters, or from the
        strand concentrations: halving every stated concentration would bring
        the Owczarzy bias to
        {{ signed(MEASURED_TM_BENCHMARK.halvedConcentrationBias) }} °C. The
        fixture uses the published total strand concentration C<sub>T</sub>
        (C<sub>T</sub>/4 in the equation), so a convention slip would have to be
        in the source tables. Owczarzy's correction carries it to every salt
        level (bias
        <template
          v-for="(b, i) in MEASURED_TM_BENCHMARK.biasBySalt"
          :key="b.naM"
          >{{ i ? ", " : "" }}{{ signed(b.owczarzy2008) }} at
          {{ b.naM }} M</template
        >). The SantaLucia salt term over-corrects at intermediate salt
        (<template
          v-for="(b, i) in MEASURED_TM_BENCHMARK.biasBySalt"
          :key="`s${b.naM}`"
          >{{ i ? ", " : "" }}{{ signed(b.santalucia1998) }}</template
        >), so its small overall bias is partly cancellation; its lower error
        here is real but not evidence of a better salt model. The default stays
        because these measurements contain no Mg²⁺, and PCR buffers do:
        <a
          href="https://doi.org/10.1021/bi702363u"
          class="cite"
          target="_blank"
          rel="noopener"
          >Owczarzy 2008</a
        >
        is the better-supported treatment of Mg²⁺, which this dataset cannot
        test. No offset was fitted to these data. No single offset applies,
        though: on the Owczarzy design the default model reads
        {{ signed(MEASURED_TM_BENCHMARK.split.design.owczarzy2008.bias) }} °C
        (mean absolute error
        {{ MEASURED_TM_BENCHMARK.split.design.owczarzy2008.mae.toFixed(1) }}
        °C), but on the
        {{ MEASURED_TM_BENCHMARK.split.independent.n }} measurements that were
        not used to fit it, it reads
        {{ signed(MEASURED_TM_BENCHMARK.split.independent.owczarzy2008.bias) }}
        °C with an error of
        {{
          MEASURED_TM_BENCHMARK.split.independent.owczarzy2008.mae.toFixed(1)
        }}
        °C (SantaLucia salt:
        {{
          signed(MEASURED_TM_BENCHMARK.split.independent.santalucia1998.bias)
        }}
        and
        {{
          MEASURED_TM_BENCHMARK.split.independent.santalucia1998.mae.toFixed(1)
        }}
        °C). For a sequence outside the training data, expect a typical (mean
        absolute) error of about
        {{
          MEASURED_TM_BENCHMARK.split.independent.owczarzy2008.mae.toFixed(1)
        }}
        °C in predicted Tm, with larger misses for some. Much of this data
        helped derive the model:
        {{ MEASURED_TM_BENCHMARK.owczarzyDesign.measurements }} of the
        {{ MEASURED_TM_BENCHMARK.n }} measurements are the Owczarzy et al.
        (2004) design ({{ MEASURED_TM_BENCHMARK.owczarzyDesign.sequences }}
        duplexes at five salts), the data the Owczarzy salt correction was
        fitted on, so this is agreement with the measurements behind the model,
        not a fully independent test.
      </p>

      <p>
        <strong>Primer–template mismatches.</strong> The tiling design of
        <a
          href="https://doi.org/10.1373/clinchem.2013.203653"
          class="cite"
          target="_blank"
          rel="noopener"
          >Lefever et al. (2013)</a
        >
        ({{ MISMATCH_BENCHMARK.combos }} primer/template combinations, 10⁴
        copies, five master mixes) is rebuilt in the model. The two constants
        of the mismatch penalty are fitted to their single-mismatch delays by
        position (digitised from their Fig. 2B); predicting each position with
        it left out of the fit gives a mean error of
        {{ MISMATCH_FIT.lopoMae.toFixed(2) }} cycles. Not used in the fit,
        with the site search widened so its limit cannot decide the result:
        four mismatches in one primer, or three plus two over both primers,
        give no Cq within 50 cycles, as reported, while four adjacent
        mismatches near the 5' end, which the model treats as an unpaired
        tail, only delay it
        ({{ MISMATCH_BENCHMARK.checks.blocking[2]!.dCq }} cycles), the
        exception Lefever et al. also found. A single mismatch delays by the
        same amount from 20 to 2·10⁷ copies, consistent with their data
        (though in the model this follows from its structure). Two misses: a
        3'-terminal mismatch plus a second within five bases delays the model
        by {{ MISMATCH_BENCHMARK.checks.double.modelMean.toFixed(1) }} cycles
        on average, below the
        {{ MISMATCH_BENCHMARK.checks.double.reportedLo }}–{{
          MISMATCH_BENCHMARK.checks.double.reportedHi
        }}
        reported for the five mixes, and the model's double-mismatch delay
        does not grow at high input as theirs did. Mismatch type and master-mix differences
        are not modelled; for a terminal mismatch the mixes alone span
        {{ MISMATCH_FIT.mixRange[0][0].toFixed(1) }}–{{
          MISMATCH_FIT.mixRange[0][1].toFixed(1)
        }}
        cycles.
      </p>

      <h3>Not modelled yet</h3>
      <p>
        Heteroduplexes (and their melt curves), other qPCR chemistries
        (molecular beacons, dual-labelled hybridisation probes), betaine, DMSO's
        effect on the polymerase (only its effect on Tm is modelled), the effect
        of high Mg²⁺ on fidelity and enzyme activity, mismatch type at priming
        sites, indel-aware chimera estimates, genomic DNA in RT-PCR, and
        outer-primer carry-over in nested PCR. Simplified: DMSO lowers long-DNA
        melting by the oligonucleotide rate (0.75 °C per %); denaturation is the
        equilibrium separated fraction at the setpoint (no sample-temperature
        overshoot or hold kinetics), and long-DNA melting in PCR buffer is
        uncertain by about ±2 °C, so predictions for GC-rich products or very
        high Mg²⁺ (beyond ~5 mM, outside the range the Mg²⁺ equivalence was
        derived for) are the least reliable; probe occupancy is taken at the
        extension temperature and does not compete with re-annealing product
        strands; Monte Carlo Cq values are computed for the target alone, so
        with a probe or strong primer dimers their absolute Cq can differ from
        the displayed curve. The template is only the pasted sequence:
        off-target sites elsewhere in a genome are not searched.
      </p>
    </article>
  </div>
</template>

<script setup lang="ts">
import {
  BENCHMARKS,
  DIMER_END_RULE,
  HAIRPIN_DETECTION,
  DILUTION_BENCHMARK,
  COMPETITION_CALIBRATION,
  MISMATCH_BENCHMARK,
  LOW_COPY_BENCHMARK,
  GENOME_TM_BENCHMARK,
  GENOME_TM_NOTES,
  INHIBITOR_SHIFTS,
  DIMER_NTC,
  MEASURED_TM_BENCHMARK,
  MELT_BENCHMARK,
} from "~/utils/pcr/benchmarks";
import { TECHNICAL_SD_CQ } from "~/utils/pcr/stochastic";
import {
  MISMATCH_FIT,
  signed,
  dilutionMeans,
  sensCqMax,
  sensDominant,
  benchFmt,
  ciText,
  lowCopyFloor,
  dimerRow,
  dimerBias,
} from "~/utils/pcr/docs";

const url = "https://pcrsim.martin-sivak.com/validation";
useSeoMeta({
  title: "PCRsim validation and limitations",
  description: "How accurate PCRsim is against published data, which predictions rest on assumptions, and what it does not model.",
  ogTitle: "PCRsim validation and limitations",
  ogDescription: "How accurate PCRsim is against published data, which predictions rest on assumptions, and what it does not model.",
  ogUrl: url,
  ogType: "article",
  twitterTitle: "PCRsim validation and limitations",
});
useHead({
  link: [{ rel: "canonical", href: url }],
  script: [
    {
      type: "application/ld+json",
      innerHTML: JSON.stringify({
        "@context": "https://schema.org",
        "@type": "TechArticle",
        headline: "PCRsim validation and limitations",
        url,
        inLanguage: "en",
        about: { "@id": "https://pcrsim.martin-sivak.com/#app" },
        author: { "@id": "https://martin-sivak.com/#identity" },
      }),
    },
  ],
});
</script>

<style scoped src="~/assets/css/docs.css"></style>
