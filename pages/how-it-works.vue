<template>
  <div class="site-wrap pt-[clamp(40px,6vw,80px)] pb-[clamp(72px,8vw,96px)]">
    <p class="text-muted mb-6 text-[14px]">
      <a href="/" class="ul">← Back to the simulator</a>
    </p>
    <article class="how flex flex-col">
      <h1 class="h2">How the model works</h1>
      <p>
        Each step is a published model where one exists and a labelled
        assumption where it does not. Assumed constants are marked
        <em>assumed</em> here and <code>ASSUMED</code> in the source. Absolute
        yields and Ct values are illustrative; trends (what happens when you
        raise the annealing temperature, shorten the extension, add template)
        are what the model is for.
      </p>

      <h3 id="how-tm">1 · Primer melting temperature</h3>
      <p>
        Nearest-neighbour model with the
        <a
          href="https://doi.org/10.1073/pnas.95.4.1460"
          class="cite"
          target="_blank"
          rel="noopener"
          >SantaLucia (1998)</a
        >
        unified parameters:
        <code>Tm = ΔH / (ΔS + R ln(C<sub>T</sub>/4))</code> at 1 M Na⁺, then
        corrected for monovalent ions and Mg²⁺ with Owczarzy et al. (<a
          href="https://doi.org/10.1021/bi034621r"
          class="cite"
          target="_blank"
          rel="noopener"
          >2004</a
        >,
        <a
          href="https://doi.org/10.1021/bi702363u"
          class="cite"
          target="_blank"
          rel="noopener"
          >2008</a
        >), including Mg²⁺ bound by dNTPs (K<sub>a</sub> = 3·10⁴ M⁻¹). As
        published, the 2008 correction switches regime with the ratio R =
        √[Mg²⁺]/[Mon⁺]: below 0.22 the monovalent formula alone is used, so Tm
        can step slightly as Mg²⁺ crosses that ratio. DMSO lowers Tm by 0.75 °C
        per % (<a
          href="https://doi.org/10.1093/clinchem/47.11.1956"
          class="cite"
          target="_blank"
          rel="noopener"
          >von Ahsen et al. 2001</a
        >). Betaine is not modelled: it makes AT and GC pairs equally stable at
        5.2 M (<a
          href="https://doi.org/10.1021/bi00052a019"
          class="cite"
          target="_blank"
          rel="noopener"
          >Rees et al. 1993</a
        >), but no validated correction for oligonucleotide Tm exists, and we do
        not invent one.
      </p>

      <h3 id="how-structures">2 · Hairpins and dimers</h3>
      <p>
        Minimum-free-energy folding by dynamic programming (<a
          href="https://doi.org/10.1093/nar/9.1.133"
          class="cite"
          target="_blank"
          rel="noopener"
          >Zuker &amp; Stiegler 1981</a
        >) with the DNA energy model of
        <a
          href="https://doi.org/10.1146/annurev.biophys.32.110601.141800"
          class="cite"
          target="_blank"
          rel="noopener"
          >SantaLucia &amp; Hicks (2004)</a
        >: Watson–Crick stacks, single mismatches, terminal mismatches, dangling
        ends, bulges, internal loops (with the asymmetry penalty) and hairpin
        loops, plus duplex initiation and terminal AT penalties. Entropies are
        salt-corrected per base-pair step with the SantaLucia salt term at the
        von Ahsen Na⁺ equivalent, as Primer3's thal does, so structure Tm values
        can differ by about a degree from primer Tm, which uses Owczarzy 2008.
        Dimer Tm follows Primer3's convention of treating the primer
        concentration as C<sub>T</sub> (C<sub>T</sub>/4 for two different
        primers); with each primer at that concentration the strict value is
        about 1 °C higher. Self-dimers use C<sub>T</sub>, as two copies of one
        strand should, plus the symmetry term when the pairing is symmetric. The
        parameter tables were extracted from Primer3's machine-readable copy of
        the 2004 set and checked for internal consistency. Where the overhanging
        bases at a duplex end could pair, the end is scored as a dangle (the
        helix would simply continue if they paired); this is our
        <em>assumption</em>, not part of the published rules, and Primer3 uses
        its Watson–Crick terminal-mismatch entries there instead. Adopting it
        improved agreement for mismatched duplexes and worsened one hairpin (the
        largest hairpin difference rose from 1.7 to 2.4 kcal/mol). Not included:
        multibranch loops (irrelevant at primer length), tetraloop/triloop
        bonuses (their units in the source files are inconsistent, so we leave
        them out rather than guess) and coaxial stacking. The primer report
        shows the most stable structure and the most stable one that pairs a 3'
        end, since only those can be extended. Primers folded into a hairpin at
        the annealing temperature are unavailable for priming in the kinetic
        model.
      </p>

      <h3 id="how-products">3 · Binding sites and products</h3>
      <p>
        Both primers are compared with both strands at every position, allowing
        up to three mismatches (no gaps). Sites are anchored at the primer's 3'
        end and extended towards the 5' end only while that pays (+1 per paired
        base, −3 per mismatch, at least 12 nt), so a 5' tail such as a
        restriction site, adapter or T7 promoter is recognised: it stays
        unpaired on the original template, the first cycles prime at the
        anchored segment's Tm, and the product carries the tails. Each candidate
        site is scored as a duplex with the same 2004 mismatch,
        terminal-mismatch and dangling-end parameters. A mismatch's effect on
        extension depends on its distance d from the 3' end: it multiplies the
        chance of extension by 2^−(A·e^(−d/λ)), with A =
        {{ MISMATCH_FIT.used.a }} and λ = {{ MISMATCH_FIT.used.lambda }} fitted
        to the single-mismatch delays of
        <a
          href="https://doi.org/10.1373/clinchem.2013.203653"
          class="cite"
          target="_blank"
          rel="noopener"
          >Lefever et al. (2013)</a
        >
        (×{{ (2 ** -MISMATCH_FIT.used.a).toFixed(3) }} at the terminal base,
        ×{{
          (
            2 ** -(MISMATCH_FIT.used.a * Math.exp(-4 / MISMATCH_FIT.used.lambda))
          ).toFixed(2)
        }}
        four bases in; see Validation). Mismatch type and
        master mix also matter
        (<a
          href="https://doi.org/10.1093/nar/18.4.999"
          class="cite"
          target="_blank"
          rel="noopener"
          >Kwok et al. 1990</a
        >) and are ignored here. Every forward-facing site paired
        with every downstream reverse-facing site within 15 kb is a candidate
        product, including single-primer products. If an intended pair has no
        exact product (a variant strain or allele), its most extendable
        mismatched product (up to four mismatches in total) is still reported as
        the target, flagged with where the mismatches sit.
      </p>

      <h3 id="how-amp">4 · Amplification, cycle by cycle</h3>
      <p>
        Each cycle is simulated as three steps: denaturation, annealing and
        extension. Strands are tracked per product: template → long product (one
        defined end) → defined product, which gives the usual two-cycle lag. In
        each cycle a denatured strand is copied with probability
      </p>
      <p class="eq">
        <code
          >p = D · capture(θ) · f<sub>ext</sub> · f<sub>comp</sub> · f<sub
            >cap</sub
          >
          · f<sub>Mg</sub> · f<sub>E</sub> · q</code
        >
      </p>
      <ul>
        <li>
          <strong>D</strong>: fraction of product strands that separate at the
          denaturation temperature, from the same melting model as the melt
          curves (section 7), so the two agree. Two strands must find each other
          to stay paired, so separation is evaluated each cycle at the product's
          current concentration: easy while product is scarce, harder as it
          accumulates. A product whose GC-rich domain is near the denaturation
          temperature therefore amplifies late and plateaus low rather than
          failing outright.
        </li>
        <li>
          <strong>θ</strong>: fraction of priming sites occupied at the
          annealing temperature, from competing equilibria on the site:
          <code>θ = x/(1 + K<sub>s</sub> + x)</code>, with
          <code>x = K·[free primer]</code> from the same thermodynamics as the
          Tm, and K<sub>s</sub> for template secondary structure covering the
          site (folded at the annealing temperature). Primer folded into a
          hairpin is not free. <strong>capture</strong> =
          <code>1 − e<sup>−k·θ·t</sup></code
          >: bound primers are extended and trapped at rate k = 0.5 s⁻¹
          (<em>assumed</em>), which is why annealing a few degrees above Tm
          still works.
        </li>
        <li>
          <strong>f<sub>ext</sub></strong
          >: chance that the polymerase finishes the amplicon in the extension
          time, plus the ramp up from the annealing temperature (3 °C/s,
          <em>assumed</em>). Time needed = L/v + W + stalls: rate v (Taq ≈ 60
          nt/s,
          <a
            href="https://doi.org/10.1073/pnas.85.24.9436"
            class="cite"
            target="_blank"
            rel="noopener"
            >Innis et al. 1988</a
          >; Pfu ≈ 25 nt/s with processivity under 20 nt,
          <a
            href="https://doi.org/10.1128/aem.63.11.4504-4510.1997"
            class="cite"
            target="_blank"
            rel="noopener"
            >Takagi et al. 1997</a
          >), W the waits for the polymerase to rebind after each of the L/P
          dissociations (exponential, mean 0.25 s, <em>assumed</em>). 95 % of 1
          kb strands then finish in about 40 s with Taq, 1.5 min with Pfu and 25
          s with the Sso7d-fusion enzyme (rate <em>assumed</em> 80 nt/s), in
          line with common protocol guidance (30 s–1 min, 1–2 min and 15–30 s
          per kb; for the fusion enzyme by construction, since its rate was
          chosen within that guidance), and completion falls off gradually with
          length rather than at a cliff. Stalls at hairpins inside the amplicon
          use a passive-unwinding picture (<a
            href="https://doi.org/10.1103/physreve.71.011904"
            class="cite"
            target="_blank"
            rel="noopener"
            >Betterton &amp; Jülicher 2005</a
          >): the polymerase steps only when the base pair ahead is open, so it
          waits at each pair of a stem for that pair to fray, about
          <code>e<sup>−ΔG<sub>stack</sub>/RT</sup>/v</code> seconds (or for the
          rest of the hairpin to melt, if that is likelier), weighted by the
          chance the hairpin is folded. A very stable 16-bp GC stem costs just
          under a second at 72 °C, so stalls rarely limit a 30–60 s extension;
          GC-rich structure matters more through denaturation and primer-site
          access. This is an upper bound since real polymerases help open the
          fork. Per-molecule rates spread ±30 % (<em>assumed</em>); low dNTP
          (K<sub>m</sub> 15 µM, <em>assumed</em>) slows v.
        </li>
        <li>
          <strong>f<sub>comp</sub></strong
          >: primer vs. complementary product strand competing for the same
          site, with hybridisation rates ∝ √length (<a
            href="https://doi.org/10.1016/0022-2836(68)90414-2"
            class="cite"
            target="_blank"
            rel="noopener"
            >Wetmur &amp; Davidson 1968</a
          >). Matters late, when product is abundant.
        </li>
        <li>
          <strong>f<sub>cap</sub></strong
          >: polymerase capacity from the unit definition (1 U = 10 nmol dNTP
          incorporated in 30 min at 74 °C). Capacity falls with heat
          inactivation (Taq half-life 40 min at 95 °C, 9 min at 97.5 °C;
          <a
            href="https://doi.org/10.1101/gr.2.4.275"
            class="cite"
            target="_blank"
            rel="noopener"
            >Lawyer et al. 1993</a
          >), with enzyme bound to product DNA (<a
            href="https://doi.org/10.1016/s0167-4781(00)00200-1"
            class="cite"
            target="_blank"
            rel="noopener"
            >Kainz 2000</a
          >; half-inhibition at 20 ng/µL is <em>assumed</em>) and with
          inhibitors (the "activity left" setting). Inhibitors such as heparin
          or humic acid mostly remove active enzyme rather than slow each
          molecule, and enzyme is normally in excess, so they also lower
          per-cycle success through a saturating availability term f<sub>E</sub>
          = <code>(1 + K)·a/(a + K)</code> with K = 0.05 (<em>assumed</em>);
          fewer active enzymes also lower the capacity in proportion. Together,
          for the ACTB example in the qPCR preset (20 µL, 0.5 U), Cq shifts by
          <template v-for="(x, i) in INHIBITOR_SHIFTS" :key="x.activity"
            >{{ i ? (i === INHIBITOR_SHIFTS.length - 1 ? " and " : ", ") : ""
            }}{{
              x.shift == null
                ? `no Cq at ${x.activity * 100} %`
                : `+${x.shift.toFixed(1)} at ${x.activity * 100} %`
            }}</template
          >
          activity; with more enzyme per µL the capacity part matters less.
        </li>
        <li>
          <strong>f<sub>Mg</sub></strong
          >: free Mg²⁺, recomputed every cycle from total Mg²⁺, the remaining
          dNTPs (K<sub>a</sub> 3·10⁴ M⁻¹,
          <a
            href="https://doi.org/10.1021/bi702363u"
            class="cite"
            target="_blank"
            rel="noopener"
            >Owczarzy 2008</a
          >) and the pyrophosphate released by synthesis (one per nucleotide;
          K<sub>a</sub> 10⁵ M⁻¹, <em>assumed</em> tighter than dNTP). Free Mg²⁺
          also feeds back into primer Tm. It scales per-cycle success once, with
          a saturating dependence (K = 0.25 mM, <em>assumed</em>), and is not
          applied again to the extension rate or capacity. <strong>q</strong> =
          0.97: imperfect cycles (<em>assumed</em>).
        </li>
      </ul>
      <p>
        Primers and dNTPs are used up as strands are made. Under standard
        conditions pyrophosphate reaches only tens of µM, so in this model it
        contributes little to the plateau, which comes mostly from polymerase
        capacity, product binding and re-annealing. Primer dimers are seeded
        from the continuous helix that ends at a primer's 3' end (at least 3 bp
        and ΔG37 below −3 kcal/mol; bulged extensions of it are not counted,
        since the polymerase needs the terminus paired), at a rate proportional
        to the fraction of primer held in that helix (ε = 10⁻⁹ per cycle, plus a
        set-up seed of 10⁻⁸ at 25 °C for non-hot-start enzymes; both
        <em>assumed</em>, chosen so that a strongly dimer-prone pair,
        ACGTACGTAAACCCGGGTTT / TTTAAACCCGGGTTTACGTA, gives a no-template Cq of
        {{ DIMER_NTC.cold.toFixed(1) }} without hot-start and
        {{ DIMER_NTC.hotStart.toFixed(1) }} with it in the qPCR preset at 3 mM
        Mg²⁺; other conditions give other values). Then they amplify like any
        other product.
      </p>
      <p>
        <strong>Template quality.</strong> With random breaks or blocking
        lesions every S bp on average, a fraction
        <code>e<sup>−L/S</sup></code> of template molecules is intact over an
        amplicon of length L (the basis of long-amplicon qPCR damage assays;
        <a
          href="https://doi.org/10.1006/meth.2000.1054"
          class="cite"
          target="_blank"
          rel="noopener"
          >Ayala-Torres et al. 2000</a
        >). Inhibitors are summarised as the fraction of polymerase activity
        left.
      </p>
      <p class="bench">
        <strong>Checks (unit tests):</strong> 10× template dilutions shift Ct by
        3.2–3.7 cycles; 100× more template gives &lt; 2× more final product
        (plateau); yield falls monotonically as annealing temperature rises
        above Tm; 3'-complementary primers form dimers in a no-template control
        while the example primers do not; a 78 % GC target fails at 95 °C and
        recovers with 98 °C and DMSO; degraded template and inhibitors delay Ct.
        These are behavioural checks. For comparisons with measured
        amplification curves see
        <a href="/validation" class="ul">Validation against published data</a>.
      </p>

      <h3 id="how-fidelity">5 · Polymerase errors and chimeras</h3>
      <p>
        Error rates per base per doubling from single-molecule sequencing (<a
          href="https://doi.org/10.1371/journal.pone.0169774"
          class="cite"
          target="_blank"
          rel="noopener"
          >Potapov &amp; Ong 2017</a
        >): Taq 1.8·10⁻⁴ counting all errors (1.5·10⁻⁴ substitutions only), Pfu
        5.1·10⁻⁶ and Pfu–Sso7d fusion (Phusion) 3.9·10⁻⁶, substitutions only, so
        the Taq figure is not like-for-like: compare 1.5·10⁻⁴ with the others.
        With their definition, a product of length L after n = log₂(final/input)
        doublings carries <code>L·n·e/2</code> errors on average, so the
        error-free fraction is <code>e<sup>−L·n·e/2</sup></code
        >. Fidelity also depends on Mg²⁺ and dNTP balance (<a
          href="https://doi.org/10.1093/nar/18.13.3739"
          class="cite"
          target="_blank"
          rel="noopener"
          >Eckert &amp; Kunkel 1990</a
        >); the rates are for each vendor's recommended buffer.
      </p>
      <p>
        Chimeras need related templates: paste several FASTA records to model a
        mixture (alleles, related species). For targets of equal length, the
        chimera fraction is <code>(n·r·D/2)·4x(1−x)</code>, where D is the span
        between the outermost differing sites, x the share of one template, and
        r = 1.1·10⁻⁴ per base per doubling, the recombination rate Potapov &amp;
        Ong measured for Taq. It is applied to all enzymes because it has not
        been measured for the others;
        <a
          href="https://doi.org/10.1093/nar/26.7.1819"
          class="cite"
          target="_blank"
          rel="noopener"
          >Judo et al. (1998)</a
        >
        found a proofreading enzyme recombined several times more than Taq.
        Recombination also rises with incomplete extension, which is not
        modelled, so read these as order-of-magnitude estimates.
      </p>

      <h3 id="how-replicates">6 · Replicates at low copy number</h3>
      <p>
        Monte Carlo mode samples each replicate's starting copies from a Poisson
        distribution and amplifies them as a branching process (each molecule
        copied with the model's per-cycle efficiency) until about 10⁴ copies,
        then follows the deterministic curve, shifted by how far the replicate
        is ahead of or behind the mean (<a
          href="https://doi.org/10.1016/s0006-3495(96)79205-6"
          class="cite"
          target="_blank"
          rel="noopener"
          >Peccoud &amp; Jacob 1996</a
        >). That captures dropouts (<code>P = e<sup>−λ</sup></code
        >) and the Ct spread at low input. Pipetting and instrument noise is
        added as a constant {{ TECHNICAL_SD_CQ }}-cycle SD per replicate,
        estimated from the low-copy benchmark below. Plateau variation and
        stochastic primer dimers in negative replicates are not sampled.
      </p>

      <h3 id="how-qpcr">7 · Real-time PCR and melt curves</h3>
      <p>
        <strong>SYBR Green</strong> reports all double-stranded DNA, primer
        dimers included. A <strong>hydrolysis probe</strong> binds inside the
        amplicon and is cleaved by the polymerase's 5'→3' exonuclease as it
        extends through (<a
          href="https://doi.org/10.1073/pnas.88.16.7276"
          class="cite"
          target="_blank"
          rel="noopener"
          >Holland et al. 1991</a
        >). Each new extension along a probe-bound strand cleaves one probe with
        probability equal to the probe's occupancy at the extension temperature,
        from the same mismatch-aware thermodynamics as the primers. Only
        products carrying the probe site give signal, and proofreading enzymes
        without 5'→3' exonuclease (Pfu, Sso7d fusions) give none. Thresholds are
        1 ng/µL dsDNA (SYBR) and 1 % of probe cleaved (<em>assumed</em>;
        instruments set their own). Extension speed falls at lower temperature,
        following Taq measurements of
        <a
          href="https://doi.org/10.1073/pnas.85.24.9436"
          class="cite"
          target="_blank"
          rel="noopener"
          >Innis et al. (1988)</a
        >: about 60 nt/s at 70 °C, 24 at 55 °C, 1.5 at 37 °C.
      </p>
      <p>
        <strong>Efficiency</strong> is reported two ways: from the slope of
        log(signal) over the log-linear window of one curve (as in LinRegPCR,
        <a
          href="https://doi.org/10.1016/s0304-3940(02)01423-4"
          class="cite"
          target="_blank"
          rel="noopener"
          >Ramakers et al. 2003</a
        >) and from a standard curve, where the same reaction is run over a
        dilution series and <code>E = 10<sup>−1/slope</sup> − 1</code>.
        Inhibitors carried with the template are diluted with it, so a
        contaminated sample bends the top of the curve; the most concentrated
        points are dropped while R² &lt; 0.98 or they come up later than the
        next dilution.
      </p>
      <p>
        <strong>Melt curves</strong> come from an exact Ising/zipper model of
        each product (the Zimm–Bragg/Poland family reviewed by
        <a
          href="https://doi.org/10.1016/0370-1573(85)90060-2"
          class="cite"
          target="_blank"
          rel="noopener"
          >Wartell &amp; Benight 1985</a
        >): each base pair is open or closed, neighbouring closed pairs gain the
        nearest-neighbour stacking free energy, every internal loop costs a
        cooperativity factor σ = 10⁻⁵ (<em>assumed</em>), and separated strands
        carry the bimolecular initiation term. Oligonucleotide stacks
        overestimate polymer stability, so each class of stack is re-anchored to
        the polymer melting relation of
        <a
          href="https://doi.org/10.1002/bip.360101223"
          class="cite"
          target="_blank"
          rel="noopener"
          >Frank-Kamenetskii (1971)</a
        >
        for the buffer's ions, with Mg²⁺ counted as a Na⁺ equivalent, [Na⁺]<sub
          >eq</sub
        >
        = [Mon⁺] + 120·√[free Mg²⁺] mM (<a
          href="https://doi.org/10.1093/clinchem/47.11.1956"
          class="cite"
          target="_blank"
          rel="noopener"
          >von Ahsen et al. 2001</a
        >), with free Mg²⁺ from the same dNTP binding equilibrium the kinetics
        use, so melting rises steadily with both Mg²⁺ and K⁺. (Oligo Tm in
        SantaLucia mode and structure energies keep Primer3's simpler Mg²⁺ −
        dNTP, so they stay comparable with Primer3; that rule has a kink where
        Mg²⁺ equals the dNTP concentration.) With that anchoring, the model's
        absorbance midpoint reproduces
        <a
          href="https://doi.org/10.1016/s0022-2836(62)80066-7"
          class="cite"
          target="_blank"
          rel="noopener"
          >Marmur &amp; Doty (1962)</a
        >
        to within {{ MELT_BENCHMARK.mae.toFixed(2) }} °C on average (max
        {{ MELT_BENCHMARK.max.toFixed(2) }} °C) at five GC levels from 30 to 70
        %, a consistency check, since that relation was used to choose the
        anchoring.
      </p>
      <p class="bench">
        <strong>Limits:</strong> the Na⁺-equivalent rule for Mg²⁺ was derived
        for oligonucleotides and none of the long-DNA benchmarks contain Mg²⁺,
        so absolute melting temperatures in PCR buffers are the least certain
        part of the model (an earlier version extrapolated the Owczarzy 2008
        oligo correction instead; it lost almost all Mg²⁺ dependence and was
        replaced after independent review). SYBR binding (which stabilises the
        duplex), dye fluorescence changing with temperature, heteroduplexes and
        the heating rate are not modelled. Even
        <a
          href="https://doi.org/10.1093/bioinformatics/btr065"
          class="cite"
          target="_blank"
          rel="noopener"
          >uMelt</a
        >, a dedicated melting predictor, notes that absolute melting
        temperatures depend on the chosen parameters, so read peak positions
        relative to each other. The probe suggestion is model-based, not a
        validated design.
      </p>

      <h3 id="how-variants">8 · Protocol variants</h3>
      <ul>
        <li>
          <strong>Touchdown</strong> (<a
            href="https://doi.org/10.1093/nar/19.14.4008"
            class="cite"
            target="_blank"
            rel="noopener"
            >Don et al. 1991</a
          >): the annealing temperature steps down each cycle. Nothing special
          is coded for it: because mismatched sites hardly prime in the hot
          early cycles, the specific product gets a head start, and in the tests
          the target: off-target ratio improves more than 3× over constant low
          annealing.
        </li>
        <li>
          <strong>Gradient</strong>: the same reaction at evenly spaced
          annealing temperatures, one gel lane each. Template-structure effects
          are evaluated at the main annealing temperature for every lane (an
          approximation).
        </li>
        <li>
          <strong>Multiplex</strong>: every primer pair in one tube. Products
          from a forward primer of one pair and a reverse primer of another are
          off-target; dimers are checked for every primer combination. Pairs
          share polymerase, dNTPs and Mg²⁺, so a dominant target suppresses the
          others late in the run; a per-pair primer concentration lets you try
          primer-limited multiplexing.
        </li>
        <li>
          <strong>RT-PCR</strong>: RT yield depends on the gene, priming
          strategy and RNA amount and cannot be predicted from sequence (<a
            href="https://doi.org/10.1373/clinchem.2003.026161"
            class="cite"
            target="_blank"
            rel="noopener"
            >Ståhlberg et al. 2004</a
          >), so its efficiency is an input. The model adds how much cDNA covers
          the amplicon: e<sup>−L/λ</sup> from a gene-specific primer, e<sup
            >−d/λ</sup
          >
          from oligo(dT) with d the distance to the RNA's 3' end, e<sup
            >−L/F</sup
          >
          for random hexamers (λ = 2 kb and F = 800 nt <em>assumed</em>).
          First-strand cDNA is single-stranded, so only the forward primer
          primes it in the first cycle. Genomic DNA contamination is not
          modelled.
        </li>
        <li>
          <strong>Nested PCR</strong>: round 1 runs with the outer primers; the
          transferred volume carries all round-1 products and leftover template
          into round 2 with the inner primers, where only products containing
          both inner sites can amplify. Carried-over outer primers are ignored
          (diluted ~50× by a 1 µL transfer).
        </li>
      </ul>

      <h3 id="how-gel">9 · Gel</h3>
      <p>
        Distance travelled is a logistic function of log₁₀(bp), linear across
        the resolving range for the agarose percentage (<a
          href="https://doi.org/10.1128/jvi.14.5.1235-1244.1974"
          class="cite"
          target="_blank"
          rel="noopener"
          >Helling et al. 1974</a
        >; ranges from Sambrook &amp; Russell 2001) and compressed outside it.
        Brightness is proportional to mass and saturates (<code
          >1 − e<sup>−ng/40</sup></code
        >, <em>assumed</em>). Blur, smile and grain are cosmetic.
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

const url = "https://pcrsim.martin-sivak.com/how-it-works";
useSeoMeta({
  title: "How PCRsim works",
  description: "The published models and labelled assumptions behind each step of the PCRsim simulation.",
  ogTitle: "How PCRsim works",
  ogDescription: "The published models and labelled assumptions behind each step of the PCRsim simulation.",
  ogUrl: url,
  ogType: "article",
  twitterTitle: "How PCRsim works",
});
useHead({
  link: [{ rel: "canonical", href: url }],
  script: [
    {
      type: "application/ld+json",
      innerHTML: JSON.stringify({
        "@context": "https://schema.org",
        "@type": "TechArticle",
        headline: "How PCRsim works",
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
