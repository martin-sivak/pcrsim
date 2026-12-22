<template>
  <section
    aria-labelledby="pcr-h"
    class="pcr site-wrap flex flex-col gap-10 pt-[clamp(56px,8vw,112px)] pb-[clamp(72px,8vw,96px)]"
  >
    <div class="section-head">
      <span class="label">Simulator</span>
      <div class="head-main flex flex-col gap-4">
        <h1
          id="pcr-h"
          class="display"
        >
          PCRsim: a PCR and qPCR simulator
        </h1>
        <p class="text-body m-0 max-w-[680px]">
          Paste a template and a primer pair, set the conditions, and see what
          the reaction would produce: primer thermodynamics, every product the
          primers can make, amplification curves and a gel. Everything runs in
          your browser. It is a teaching and planning model, not a substitute
          for the bench —
          <a href="#how" class="ul">see how it works and where it is wrong</a>.
        </p>
      </div>
    </div>

    <div
      class="grid grid-cols-1 items-start gap-6 lg:grid-cols-[minmax(0,400px)_minmax(0,1fr)]"
    >
      <!-- ===================== Inputs ===================== -->
      <form id="inputs" class="flex min-w-0 flex-col gap-6" @submit.prevent>
        <div class="glass card">
          <div class="flex flex-wrap items-center justify-between gap-3">
            <h2 class="panel-h">Mode</h2>
            <div class="toggle-group" role="group" aria-label="Simulation mode">
              <button
                type="button"
                :aria-pressed="!qpcrOpts.enabled"
                @click="qpcrOpts.enabled = false"
              >
                End-point PCR
              </button>
              <button
                type="button"
                :aria-pressed="qpcrOpts.enabled"
                @click="qpcrOpts.enabled = true"
              >
                Real-time (qPCR)
              </button>
            </div>
          </div>
          <template v-if="qpcrOpts.enabled">
            <div class="grid grid-cols-2 gap-3">
              <label class="field">
                <span class="field-label">Chemistry</span>
                <select v-model="qpcrOpts.chemistry">
                  <option value="sybr">SYBR Green (dsDNA dye)</option>
                  <option value="probe">Hydrolysis probe</option>
                </select>
              </label>
              <label class="field">
                <span class="field-label">Standard curve</span>
                <select v-model.number="qpcrOpts.dilutionFactor">
                  <option :value="0">Off</option>
                  <option :value="10">10-fold dilutions</option>
                  <option :value="5">5-fold dilutions</option>
                  <option :value="2">2-fold dilutions</option>
                </select>
              </label>
            </div>
            <label v-if="qpcrOpts.dilutionFactor > 1" class="field">
              <span class="field-label"
                >Dilution points (from the template amount down)</span
              >
              <select v-model.number="qpcrOpts.points">
                <option v-for="n in [4, 5, 6, 7, 8]" :key="n" :value="n">
                  {{ n }} points
                </option>
              </select>
            </label>
            <template v-if="qpcrOpts.chemistry === 'probe'">
              <label class="field">
                <span class="field-label">Probe 5'→3'</span>
                <input
                  v-model="qpcrOpts.probe"
                  class="mono"
                  spellcheck="false"
                  autocomplete="off"
                  placeholder="20–30 nt inside the amplicon"
                />
              </label>
              <div class="grid grid-cols-2 items-end gap-3">
                <label class="field">
                  <span class="field-label">Probe</span>
                  <span class="unit-input">
                    <input
                      v-model.number="qpcrOpts.probeUm"
                      type="number"
                      min="0.01"
                      max="2"
                      step="0.05"
                    />
                    <span>µM</span>
                  </span>
                </label>
                <button
                  type="button"
                  class="chip-btn h-[42px]"
                  @click="suggest"
                >
                  Suggest a probe
                </button>
              </div>
              <span v-if="probeSuggestion" class="text-muted text-[12.5px]">{{
                probeSuggestion
              }}</span>
            </template>
            <button
              type="button"
              class="chip-btn self-start"
              @click="applyQpcrPreset"
            >
              Use two-step qPCR cycling (95/60 °C, 40 cycles, 20 µL)
            </button>
          </template>
        </div>

        <div class="glass card">
          <div class="flex flex-wrap items-center justify-between gap-2">
            <h2 class="panel-h">Template & primers</h2>
            <div class="flex flex-wrap gap-2">
              <button
                v-for="e in EXAMPLES"
                :key="e.id"
                type="button"
                class="chip-btn"
                :title="e.description"
                @click="loadExample(e.id)"
              >
                Load {{ e.id.toUpperCase() }}
              </button>
            </div>
          </div>

          <label class="field">
            <span class="field-label">
              Template DNA
              <span class="text-muted">(raw or FASTA, 5'→3' top strand)</span>
            </span>
            <textarea
              v-model="form.template"
              rows="6"
              spellcheck="false"
              autocomplete="off"
              class="mono"
            />
            <span class="hint">
              {{ templateInfo }}
            </span>
            <span class="text-muted text-[12.5px]">
              Several FASTA records = a template mixture (alleles, related
              species); add <code>fraction=0.3</code> to a header to set its
              share.
            </span>
          </label>

          <label class="flex items-center gap-2 text-[14px]">
            <input v-model="form.circular" type="checkbox" />
            Circular template (plasmid)
          </label>

          <label class="field">
            <span class="field-label">Forward primer 5'→3'</span>
            <input
              v-model="form.forward"
              class="mono"
              spellcheck="false"
              autocomplete="off"
            />
          </label>
          <label class="field">
            <span class="field-label">Reverse primer 5'→3'</span>
            <input
              v-model="form.reverse"
              class="mono"
              spellcheck="false"
              autocomplete="off"
            />
          </label>
        </div>

        <div class="glass card">
          <div class="flex flex-wrap items-center justify-between gap-2">
            <h2 class="panel-h">Protocol variants</h2>
            <div class="flex flex-wrap gap-2">
              <button
                type="button"
                class="chip-btn"
                @click="loadMultiplexExample"
              >
                Load duplex
              </button>
              <button type="button" class="chip-btn" @click="loadNestedExample">
                Load nested
              </button>
            </div>
          </div>

          <label class="flex items-center gap-2 text-[14px]">
            <input v-model="variants.rt" type="checkbox" />
            Template is RNA (RT-PCR)
          </label>
          <div v-if="variants.rt" class="grid grid-cols-2 gap-3">
            <label class="field">
              <span class="field-label">RT priming</span>
              <select v-model="variants.rtPriming">
                <option value="gene-specific">
                  Gene-specific (reverse primer)
                </option>
                <option value="oligo-dT">Oligo(dT)</option>
                <option value="random">Random hexamers</option>
              </select>
            </label>
            <label class="field">
              <span class="field-label">RT efficiency</span>
              <span class="unit-input">
                <input
                  v-model.number="variants.rtEfficiencyPct"
                  type="number"
                  min="0"
                  max="100"
                  step="5"
                />
                <span>%</span>
              </span>
            </label>
          </div>

          <label class="flex items-center gap-2 text-[14px]">
            <input v-model="variants.touchdown" type="checkbox" />
            Touchdown annealing
          </label>
          <div v-if="variants.touchdown" class="grid grid-cols-3 gap-3">
            <label class="field">
              <span class="field-label">Start</span>
              <span class="unit-input"
                ><input
                  v-model.number="variants.tdStartC"
                  type="number"
                  min="40"
                  max="75"
                  step="0.5"
                /><span>°C</span></span
              >
            </label>
            <label class="field">
              <span class="field-label">Step</span>
              <span class="unit-input"
                ><input
                  v-model.number="variants.tdStepC"
                  type="number"
                  min="0.1"
                  max="5"
                  step="0.5"
                /><span>°C</span></span
              >
            </label>
            <label class="field">
              <span class="field-label">Every</span>
              <span class="unit-input"
                ><input
                  v-model.number="variants.tdEvery"
                  type="number"
                  min="1"
                  max="10"
                  step="1"
                /><span>cyc</span></span
              >
            </label>
          </div>

          <div class="flex flex-col gap-3">
            <div class="flex items-center justify-between gap-2">
              <span class="text-[14px]">Multiplex: extra primer pairs</span>
              <button
                type="button"
                class="chip-btn"
                :disabled="(form.extraPairs?.length ?? 0) >= 5"
                @click="addPair"
              >
                Add pair
              </button>
            </div>
            <div v-for="(pp, i) in form.extraPairs" :key="i" class="pair-row">
              <div class="flex items-center gap-2">
                <input
                  v-model="pp.name"
                  class="min-w-0 flex-1"
                  aria-label="Pair name"
                />
                <span class="unit-input w-[110px] flex-none">
                  <input
                    v-model.number="pp.primerUm"
                    type="number"
                    min="0"
                    step="0.05"
                    placeholder="same"
                    aria-label="Primer concentration for this pair"
                  />
                  <span>µM</span>
                </span>
                <button
                  type="button"
                  class="iconbtn h-[38px] w-[38px]"
                  :aria-label="`Remove ${pp.name}`"
                  @click="removePair(i)"
                >
                  ×
                </button>
              </div>
              <input
                v-model="pp.forward"
                class="mono"
                spellcheck="false"
                placeholder="Forward 5'→3'"
                aria-label="Forward primer"
              />
              <input
                v-model="pp.reverse"
                class="mono"
                spellcheck="false"
                placeholder="Reverse 5'→3'"
                aria-label="Reverse primer"
              />
            </div>
          </div>

          <label class="flex items-center gap-2 text-[14px]">
            <input v-model="variants.nested" type="checkbox" />
            Nested PCR (the primers above are the inner pair)
          </label>
          <template v-if="variants.nested">
            <input
              v-model="variants.outerForward"
              class="mono"
              spellcheck="false"
              placeholder="Outer forward 5'→3'"
              aria-label="Outer forward primer"
            />
            <input
              v-model="variants.outerReverse"
              class="mono"
              spellcheck="false"
              placeholder="Outer reverse 5'→3'"
              aria-label="Outer reverse primer"
            />
            <div class="grid grid-cols-2 gap-3">
              <label class="field">
                <span class="field-label">Round-1 cycles</span>
                <input
                  v-model.number="variants.round1Cycles"
                  type="number"
                  min="1"
                  max="60"
                />
              </label>
              <label class="field">
                <span class="field-label">Transfer to round 2</span>
                <span class="unit-input"
                  ><input
                    v-model.number="variants.transferUl"
                    type="number"
                    min="0.1"
                    max="10"
                    step="0.5"
                  /><span>µL</span></span
                >
              </label>
            </div>
          </template>

          <label class="flex items-center gap-2 text-[14px]">
            <input v-model="variants.gradient" type="checkbox" />
            Annealing gradient (one gel lane per temperature)
          </label>
          <div v-if="variants.gradient" class="grid grid-cols-3 gap-3">
            <label class="field">
              <span class="field-label">From</span>
              <span class="unit-input"
                ><input
                  v-model.number="variants.gradFromC"
                  type="number"
                  min="40"
                  max="75"
                  step="0.5"
                /><span>°C</span></span
              >
            </label>
            <label class="field">
              <span class="field-label">To</span>
              <span class="unit-input"
                ><input
                  v-model.number="variants.gradToC"
                  type="number"
                  min="40"
                  max="75"
                  step="0.5"
                /><span>°C</span></span
              >
            </label>
            <label class="field">
              <span class="field-label">Lanes</span>
              <input
                v-model.number="variants.gradLanes"
                type="number"
                min="2"
                max="12"
              />
            </label>
          </div>
        </div>

        <div class="glass card">
          <h2 class="panel-h">Template amount &amp; quality</h2>
          <div class="grid grid-cols-2 gap-3">
            <label class="field">
              <span class="field-label">Amount</span>
              <input
                v-model.number="form.templateAmount"
                type="number"
                min="0"
                step="any"
              />
            </label>
            <label class="field">
              <span class="field-label">Unit</span>
              <select v-model="form.templateUnit">
                <option value="copies">copies</option>
                <option value="ng">ng</option>
              </select>
            </label>
          </div>
          <label v-if="form.templateUnit === 'ng'" class="field">
            <span class="field-label">
              Size of the template molecule, bp
              <span class="text-muted">(blank = pasted length)</span>
            </span>
            <input
              v-model.number="form.moleculeLengthBp"
              type="number"
              min="1"
              step="any"
              placeholder="e.g. 3.1e9 for human genomic DNA"
            />
          </label>
          <label v-if="variants.rt && form.templateUnit === 'ng'" class="field">
            <span class="field-label">
              Target transcripts per ng total RNA
              <span class="text-muted">(blank = pure transcript)</span>
            </span>
            <input
              v-model.number="variants.rtCopiesPerNg"
              type="number"
              min="0"
              step="any"
              placeholder="e.g. 1e4 for a moderate mRNA"
            />
          </label>
          <span class="hint">
            ≈ {{ sci(result.templateCopies ?? 0) }}
            {{ variants.rt ? "target transcript" : "template" }} copies in the
            reaction.
          </span>
          <div class="grid grid-cols-2 gap-3">
            <label class="field">
              <span class="field-label">Mean fragment length</span>
              <span class="unit-input">
                <input
                  v-model.number="form.templateFragmentBp"
                  type="number"
                  min="20"
                  step="any"
                  placeholder="intact"
                />
                <span>bp</span>
              </span>
            </label>
            <label class="field">
              <span class="field-label">Polymerase activity left</span>
              <span class="unit-input">
                <input
                  v-model.number="opts.inhibitorPct"
                  type="number"
                  min="0"
                  max="100"
                  step="5"
                />
                <span>%</span>
              </span>
            </label>
          </div>
          <span class="text-muted text-[12.5px]">
            Fragment length: for degraded or FFPE DNA (blank = intact). Activity
            left: inhibitors carried over with the sample (100 % = none).
          </span>
          <label class="field">
            <span class="field-label">Monte Carlo replicates</span>
            <select v-model.number="opts.replicates">
              <option :value="0">Off</option>
              <option :value="200">200 replicates</option>
              <option :value="1000">1000 replicates</option>
            </select>
          </label>
        </div>

        <div class="glass card">
          <h2 class="panel-h">Cycling</h2>
          <div class="grid grid-cols-2 gap-3">
            <label v-for="f in protocolFields" :key="f.key" class="field">
              <span class="field-label">{{ f.label }}</span>
              <span class="unit-input">
                <input
                  v-model.number="form.protocol[f.key]"
                  type="number"
                  :min="f.min"
                  :max="f.max"
                  :step="f.step"
                />
                <span>{{ f.unit }}</span>
              </span>
            </label>
          </div>
        </div>

        <div class="glass card">
          <h2 class="panel-h">Reaction</h2>
          <label class="field">
            <span class="field-label">Polymerase</span>
            <select v-model="form.polymeraseId" @change="onPolymerase">
              <option v-for="p in POLYMERASES" :key="p.id" :value="p.id">
                {{ p.label }}
              </option>
            </select>
            <span class="text-muted text-[12.5px]">
              {{ polymerase.errorRateNote }}; ~{{ polymerase.rateNtPerS }} nt/s.
            </span>
          </label>
          <label class="flex items-center gap-2 text-[14px]">
            <input v-model="form.hotStart" type="checkbox" />
            Hot-start formulation
            <span class="text-muted text-[12.5px]"
              >(blocks dimer extension during setup)</span
            >
          </label>
          <div class="grid grid-cols-2 gap-3">
            <label v-for="f in reactionFields" :key="f.key" class="field">
              <span class="field-label">{{ f.label }}</span>
              <span class="unit-input">
                <input
                  v-model.number="form[f.key]"
                  type="number"
                  :min="f.min"
                  :max="f.max"
                  :step="f.step"
                />
                <span>{{ f.unit }}</span>
              </span>
            </label>
          </div>
        </div>
        <a href="#result" class="lnk text-body self-start text-[15px] lg:hidden"
          >Back to the result ↑</a
        >
      </form>

      <!-- ===================== Results ===================== -->
      <!-- Below lg the result comes first: the example is loaded, so there is one to read -->
      <div
        id="result"
        class="flex min-w-0 flex-col gap-6 max-lg:order-first"
        aria-live="polite"
      >
        <a href="#inputs" class="lnk text-body self-start text-[15px] lg:hidden"
          >Adjust the inputs ↓</a
        >
        <div v-if="result.errors.length" class="glass card">
          <h2 class="panel-h">Check the inputs</h2>
          <ul class="m-0 flex list-none flex-col gap-2 p-0">
            <li v-for="e in result.errors" :key="e" class="note note-error">
              <span class="note-tag">Error</span>{{ e }}
            </li>
          </ul>
        </div>

        <template v-else>
          <!-- Summary -->
          <div class="glass card">
            <div class="flex items-center justify-between gap-3">
              <span class="label">Result</span>
              <span class="mono text-muted text-[12px]" role="status">
                {{
                  busy
                    ? "computing…"
                    : lastMs != null
                      ? `computed in ${lastMs} ms`
                      : "up to date"
                }}
              </span>
            </div>
            <div
              class="grid grid-cols-2 gap-4 sm:grid-cols-3"
              :class="{ 'opacity-60': busy }"
            >
              <div
                v-for="s in summary"
                :key="s.label"
                class="flex flex-col gap-1"
              >
                <span class="label">{{ s.label }}</span>
                <span
                  class="text-[clamp(22px,2.4vw,30px)] leading-none font-medium tracking-[-0.02em]"
                >
                  {{ s.value }}
                </span>
                <span class="text-muted text-[13px]">{{ s.note }}</span>
              </div>
            </div>
          </div>

          <!-- Warnings -->
          <div v-if="allWarnings.length" class="glass card">
            <h2 class="panel-h">What to expect</h2>
            <a href="#how-amp" class="help-link ul">How to read this</a>
            <ul class="m-0 flex list-none flex-col gap-2 p-0">
              <li
                v-for="(w, i) in allWarnings"
                :key="i"
                class="note"
                :class="`note-${w.level}`"
              >
                <span class="note-tag">{{ levelLabel[w.level] }}</span
                >{{ w.text }}
              </li>
            </ul>
          </div>

          <!-- Primer report -->
          <div v-if="result.primers" class="glass card">
            <h2 class="panel-h">Primer report</h2>
            <a href="#how-structures" class="help-link ul">How to read this</a>
            <div class="table-wrap">
              <table>
                <thead>
                  <tr>
                    <th scope="col">Primer</th>
                    <th scope="col">Length</th>
                    <th scope="col">GC</th>
                    <th scope="col">Tm</th>
                    <th scope="col">Hairpin ΔG</th>
                    <th scope="col">Self-dimer ΔG</th>
                    <th scope="col">3' self-dimer ΔG</th>
                  </tr>
                </thead>
                <tbody>
                  <tr v-for="(p, i) in result.primers" :key="i">
                    <th scope="row">{{ primerLabel(i) }}</th>
                    <td>{{ p.length }} nt</td>
                    <td>{{ (p.gc * 100).toFixed(0) }} %</td>
                    <td>
                      {{ p.tm.toFixed(1) }} °C
                      <span
                        v-if="p.bindingTm != null"
                        class="text-muted block text-[12px]"
                        >{{ p.bindingTm.toFixed(1) }} °C on template</span
                      >
                    </td>
                    <td>{{ dg(p.hairpin?.dG) }}</td>
                    <td>{{ dg(p.selfDimer.any?.dG) }}</td>
                    <td>{{ dg(p.selfDimer.threePrime?.dG) }}</td>
                  </tr>
                </tbody>
              </table>
            </div>
            <p class="text-muted m-0 text-[13px]">
              Tm: SantaLucia nearest-neighbour, Owczarzy 2008 Mg²⁺ correction,
              at {{ form.primerUm }} µM primer<template v-if="form.dmsoPct"
                >, {{ form.dmsoPct }} % DMSO</template
              >. ΔG: minimum-free-energy structures in kcal/mol at 37 °C; more
              negative is more stable. Tm difference
              {{ result.pair!.tmDifference.toFixed(1) }} °C; cross-dimer
              {{ dg(result.pair!.crossDimer.any?.dG) }} (3' end
              {{ dg(result.pair!.crossDimer.threePrime?.dG) }}).
            </p>
            <details v-if="structures.length" class="structures">
              <summary>Show the most stable structures</summary>
              <div
                v-for="s in structures"
                :key="s.title"
                class="flex flex-col gap-1"
              >
                <span class="text-[13px]"
                  >{{ s.title }} · ΔG {{ s.dG.toFixed(1) }} kcal/mol</span
                >
                <pre>{{ s.diagram.join("\n") }}</pre>
              </div>
            </details>
          </div>

          <!-- Products -->
          <div class="glass card">
            <h2 class="panel-h">
              Products after {{ form.protocol.cycles }} cycles
            </h2>
            <a href="#how-products" class="help-link ul">How to read this</a>
            <div v-if="visibleProducts.length" class="table-wrap">
              <table>
                <thead>
                  <tr>
                    <th scope="col">Product</th>
                    <th scope="col">Size</th>
                    <th scope="col">Amount</th>
                    <th scope="col">Copies</th>
                    <th scope="col">Error-free</th>
                    <th scope="col">Where</th>
                  </tr>
                </thead>
                <tbody>
                  <tr v-for="p in visibleProducts" :key="p.id">
                    <th scope="row">
                      <span class="kind" :class="`kind-${p.kind}`">
                        <i aria-hidden="true" />{{ kindLabel[p.kind] }}
                      </span>
                    </th>
                    <td>{{ p.length }} bp</td>
                    <td>
                      {{ ng(p.massNg) }}
                      <span class="text-muted">({{ ngul(p.concNgUl) }})</span>
                    </td>
                    <td>{{ sci(p.copies) }}</td>
                    <td>
                      {{
                        p.errorFree != null && p.doublings
                          ? `${Math.round(p.errorFree * 100)} %`
                          : "—"
                      }}
                    </td>
                    <td class="where text-muted text-[13px]">
                      <template v-if="p.pairName">{{ p.pairName }} · </template
                      ><template v-if="p.template">{{ p.template }} · </template
                      >{{ p.label }} · {{ p.detail }}
                    </td>
                  </tr>
                </tbody>
              </table>
            </div>
            <p v-else class="text-muted m-0">No product is predicted.</p>
            <p v-if="hiddenProducts" class="text-muted m-0 text-[13px]">
              {{ hiddenProducts }} more possible product(s) stay below 0.01 ng
              and are not listed.
            </p>
            <details v-if="target?.sequence" class="structures">
              <summary>
                Target amplicon sequence ({{ target.length }} bp)
              </summary>
              <pre class="wrap">{{ target.sequence }}</pre>
            </details>
          </div>

          <!-- Nested: round 1 -->
          <div v-if="round1" class="glass card">
            <h2 class="panel-h">Round 1 (outer primers)</h2>
            <a href="#how-variants" class="help-link ul">How to read this</a>
            <div class="table-wrap">
              <table>
                <thead>
                  <tr>
                    <th scope="col">Product</th>
                    <th scope="col">Size</th>
                    <th scope="col">Amount</th>
                    <th scope="col">Carried into round 2</th>
                  </tr>
                </thead>
                <tbody>
                  <tr
                    v-for="p in round1.products.filter(
                      (x) => x.kind === 'target' || x.massNg >= 0.01,
                    )"
                    :key="p.id"
                  >
                    <th scope="row">
                      <span class="kind" :class="`kind-${p.kind}`"
                        ><i aria-hidden="true" />{{ kindLabel[p.kind] }}</span
                      >
                    </th>
                    <td>{{ p.length }} bp</td>
                    <td>{{ ng(p.massNg) }}</td>
                    <td>
                      {{
                        sci(p.copies * (variants.transferUl / form.volumeUl))
                      }}
                      copies
                    </td>
                  </tr>
                </tbody>
              </table>
            </div>
            <p class="text-muted m-0 text-[13px]">
              Round 1 runs {{ variants.round1Cycles }} cycles with the outer
              primers; {{ variants.transferUl }} µL of it (all products plus
              leftover template) seeds round 2 with the inner primers. Inner
              primers can only amplify round-1 products that contain both inner
              sites, which is where nested PCR gets its specificity.
            </p>
          </div>

          <!-- Diagnostics -->
          <div v-if="diagnostics.length" class="glass card">
            <h2 class="panel-h">Why the target behaves this way</h2>
            <a href="#how-amp" class="help-link ul">How to read this</a>
            <div class="table-wrap">
              <table>
                <tbody>
                  <tr v-for="d in diagnostics" :key="d.label">
                    <th scope="row">{{ d.label }}</th>
                    <td>{{ d.value }}</td>
                    <td class="where text-muted text-[13px]">{{ d.note }}</td>
                  </tr>
                </tbody>
              </table>
            </div>
          </div>

          <!-- Mixture -->
          <div v-if="(result.templates?.length ?? 0) > 1" class="glass card">
            <h2 class="panel-h">Template mixture</h2>
            <a href="#how-products" class="help-link ul">How to read this</a>
            <div class="table-wrap">
              <table>
                <thead>
                  <tr>
                    <th scope="col">Template</th>
                    <th scope="col">Length</th>
                    <th scope="col">Share</th>
                    <th scope="col">Copies</th>
                  </tr>
                </thead>
                <tbody>
                  <tr v-for="t in result.templates" :key="t.name">
                    <th scope="row">{{ t.name }}</th>
                    <td>{{ t.length.toLocaleString("en") }} bp</td>
                    <td>{{ Math.round(t.fraction * 100) }} %</td>
                    <td>{{ sci(t.copies) }}</td>
                  </tr>
                </tbody>
              </table>
            </div>
            <p v-if="result.chimeras?.length" class="m-0 text-[14.5px]">
              <template v-for="(c, i) in result.chimeras" :key="i">
                <strong>{{ (c.fraction * 100).toPrecision(2) }} %</strong> of
                {{ c.a }}/{{ c.b }} target molecules are expected to be chimeras
                (templates differ at {{ c.differences }} positions over
                {{ c.spanBp }} bp).
              </template>
            </p>
            <p v-else class="text-muted m-0 text-[13px]">
              No chimeras estimated: the target products are identical or of
              different lengths.
            </p>
          </div>

          <!-- Monte Carlo -->
          <div v-if="mc" class="glass card">
            <h2 class="panel-h">Replicates (Monte Carlo)</h2>
            <a href="#how-replicates" class="help-link ul">How to read this</a>
            <div class="grid grid-cols-2 gap-4 sm:grid-cols-4">
              <div class="flex flex-col gap-1">
                <span class="label">Detected</span>
                <span class="stat">{{ Math.round(mc.detected * 100) }} %</span>
                <span class="text-muted text-[13px]"
                  >of {{ mc.replicates }} replicates</span
                >
              </div>
              <div class="flex flex-col gap-1">
                <span class="label">No template</span>
                <span class="stat">{{ Math.round(mc.dropout * 100) }} %</span>
                <span class="text-muted text-[13px]"
                  >Poisson:
                  {{ Math.round(Math.exp(-mc.meanCopies) * 100) }} %</span
                >
              </div>
              <div class="flex flex-col gap-1">
                <span class="label">Mean Ct</span>
                <span class="stat">{{
                  mc.meanCt != null ? mc.meanCt.toFixed(1) : "—"
                }}</span>
                <span class="text-muted text-[13px]">target only</span>
              </div>
              <div class="flex flex-col gap-1">
                <span class="label">Ct SD</span>
                <span class="stat">{{
                  mc.sdCt != null ? mc.sdCt.toFixed(2) : "—"
                }}</span>
                <span class="text-muted text-[13px]">cycles</span>
              </div>
            </div>
            <CtHistogram
              :cts="mc.cts"
              :cycles="form.protocol.cycles"
              :reference="mc.referenceCt"
            />
            <p class="text-muted m-0 text-[13px]">
              Each replicate draws its template copies from a Poisson
              distribution (mean {{ mc.meanCopies.toPrecision(3) }}) and
              amplifies them as a branching process until ~10⁴ copies, after
              which it follows the deterministic curve. Dashed line: Ct at the
              mean input.
            </p>
          </div>

          <!-- Real-time amplification -->
          <div v-if="qOn" class="glass card">
            <h2 class="panel-h">
              Amplification ({{
                qpcr!.chemistry === "probe" ? "hydrolysis probe" : "SYBR Green"
              }})
            </h2>
            <a href="#how-qpcr" class="help-link ul">How to read this</a>
            <div class="grid grid-cols-2 gap-4 sm:grid-cols-4">
              <div class="flex flex-col gap-1">
                <span class="label">Cq</span>
                <span class="stat">{{
                  qpcr!.cq != null ? qpcr!.cq.toFixed(2) : "—"
                }}</span>
                <span class="text-muted text-[13px]"
                  >threshold
                  {{
                    qpcr!.chemistry === "probe"
                      ? `${qpcr!.threshold * 100} % cleaved`
                      : `${qpcr!.threshold} ng/µL`
                  }}</span
                >
              </div>
              <div class="flex flex-col gap-1">
                <span class="label">NTC Cq</span>
                <span class="stat">{{
                  qpcr!.ntcCq != null ? qpcr!.ntcCq.toFixed(1) : "none"
                }}</span>
                <span class="text-muted text-[13px]">no-template control</span>
              </div>
              <div class="flex flex-col gap-1">
                <span class="label">Curve efficiency</span>
                <span class="stat">{{
                  qpcr!.curveEfficiency != null
                    ? `${Math.round(qpcr!.curveEfficiency * 100)} %`
                    : "—"
                }}</span>
                <span class="text-muted text-[13px]">log-linear window</span>
              </div>
              <div class="flex flex-col gap-1">
                <span class="label">Standard curve</span>
                <span class="stat">{{
                  qpcr!.standard?.efficiency != null
                    ? `${Math.round(qpcr!.standard.efficiency * 100)} %`
                    : "—"
                }}</span>
                <span class="text-muted text-[13px]">{{
                  qpcr!.standard?.slope != null
                    ? `slope ${qpcr!.standard.slope.toFixed(2)}`
                    : "off"
                }}</span>
              </div>
            </div>
            <AmpChart
              :data="qpcrChart"
              :threshold="
                qpcr!.chemistry === 'probe'
                  ? qpcr!.threshold * 100
                  : qpcr!.threshold
              "
              :ct="qpcr!.cq"
              :y-label="
                qpcr!.chemistry === 'probe' ? 'Probe cleaved, %' : undefined
              "
              ct-label="Cq"
              :unit="qpcr!.chemistry === 'probe' ? '%' : undefined"
              :log-floor="qpcr!.chemistry === 'probe' ? 1e-4 : 1e-4"
              aria-label="Real-time amplification curves; Cq and efficiencies are listed above"
            />
            <p class="text-muted m-0 text-[13px]">
              <template v-if="qpcr!.chemistry === 'probe'">
                Signal = fraction of probe cleaved by the polymerase's 5'→3'
                exonuclease; only products containing the probe site count.
              </template>
              <template v-else>
                SYBR Green reports every double-stranded product, including
                primer dimers; check the melt curve below.
              </template>
              The threshold is an assumption (instruments set their own), so
              compare Cq values between conditions here rather than with your
              cycler.
            </p>
          </div>

          <!-- Probe -->
          <div v-if="qOn && qpcr!.probe" class="glass card">
            <h2 class="panel-h">Probe</h2>
            <a href="#how-qpcr" class="help-link ul">How to read this</a>
            <div class="table-wrap">
              <table>
                <tbody>
                  <tr>
                    <th scope="row">Sequence</th>
                    <td class="mono where">{{ qpcr!.probe.seq }}</td>
                  </tr>
                  <tr>
                    <th scope="row">Tm</th>
                    <td>
                      {{ qpcr!.probe.tm.toFixed(1) }} °C ({{
                        qpcr!.probe.tmAbovePrimers >= 0 ? "+" : ""
                      }}{{ qpcr!.probe.tmAbovePrimers.toFixed(1) }} °C vs
                      primers)
                    </td>
                  </tr>
                  <tr>
                    <th scope="row">Binds</th>
                    <td class="where">
                      <template v-if="qpcr!.probe.sites.length">
                        <span v-for="(st, i) in qpcr!.probe.sites" :key="i">
                          {{
                            kindLabel[result.products[st.productIndex]!.kind]
                          }}
                          {{ result.products[st.productIndex]!.length }} bp,
                          {{ st.strand === "+" ? "top" : "bottom" }} strand at
                          {{ st.start + 1 }},
                          {{
                            st.mismatches
                              ? `${st.mismatches} mismatch(es)`
                              : "exact"
                          }}<template v-if="i < qpcr!.probe.sites.length - 1"
                            >;
                          </template>
                        </span>
                      </template>
                      <template v-else>nothing</template>
                    </td>
                  </tr>
                </tbody>
              </table>
            </div>
          </div>

          <!-- Melt curve -->
          <div v-if="qOn && qpcr!.melt" class="glass card">
            <h2 class="panel-h">Melt curve</h2>
            <a href="#how-qpcr" class="help-link ul">How to read this</a>
            <XYChart
              :series="meltSeries"
              :markers="meltMarkers"
              x-label="Temperature, °C"
              y-label="−dF/dT (normalised)"
              :x-domain="[65, 98]"
              :format-x="(v: number) => `${v.toFixed(1)} °C`"
              :format-y="(v: number) => v.toFixed(3)"
              aria-label="Melt curve of the reaction; peak temperatures are labelled on the chart"
            />
            <p class="text-muted m-0 text-[13px]">
              One sharp peak suggests one product; primer dimers melt lower, and
              GC-rich domains can split a product into several peaks. Absolute
              temperatures depend on buffer, dye and heating rate (uMelt's
              authors note the same), so compare peaks with each other rather
              than with an instrument.
            </p>
          </div>

          <!-- Standard curve -->
          <div v-if="qOn && qpcr!.standard" class="glass card">
            <h2 class="panel-h">Standard curve</h2>
            <a href="#how-qpcr" class="help-link ul">How to read this</a>
            <div class="grid grid-cols-2 gap-4 sm:grid-cols-4">
              <div class="flex flex-col gap-1">
                <span class="label">Slope</span>
                <span class="stat">{{
                  qpcr!.standard.slope?.toFixed(3) ?? "—"
                }}</span>
                <span class="text-muted text-[13px]">−3.32 = 100 %</span>
              </div>
              <div class="flex flex-col gap-1">
                <span class="label">Efficiency</span>
                <span class="stat">{{
                  qpcr!.standard.efficiency != null
                    ? `${(qpcr!.standard.efficiency * 100).toFixed(1)} %`
                    : "—"
                }}</span>
                <span class="text-muted text-[13px]">10^(−1/slope) − 1</span>
              </div>
              <div class="flex flex-col gap-1">
                <span class="label">R²</span>
                <span class="stat">{{
                  qpcr!.standard.r2?.toFixed(4) ?? "—"
                }}</span>
                <span class="text-muted text-[13px]"
                  >{{ qpcr!.standard.used }} points fitted</span
                >
              </div>
              <div class="flex flex-col gap-1">
                <span class="label">Excluded</span>
                <span class="stat">{{
                  qpcr!.standard.excludedTop + qpcr!.standard.excludedBottom
                }}</span>
                <span class="text-muted text-[13px]"
                  >{{ qpcr!.standard.excludedTop }} top,
                  {{ qpcr!.standard.excludedBottom }} bottom</span
                >
              </div>
            </div>
            <XYChart
              :series="stdSeries"
              x-label="Template copies (log₁₀)"
              y-label="Cq"
              :x-tick-format="sup10Tick"
              :format-x="(v: number) => `${(10 ** v).toPrecision(3)} copies`"
              :format-y="(v: number) => `Cq ${v.toFixed(2)}`"
              aria-label="Standard curve: Cq against log template copies, with the fitted line"
            />
            <p
              v-if="stdDetected > 0 && stdDetected < 3"
              class="note note-warn m-0"
            >
              <span class="note-tag">Warning</span>Only
              {{ stdDetected }} dilution(s) reached the threshold within
              {{ form.protocol.cycles }} cycles, too few for a meaningful fit.
              {{
                form.protocol.cycles < 40
                  ? "Use 40 cycles or fewer dilution points."
                  : "Start the series higher or use fewer, smaller dilution steps."
              }}
            </p>
            <p
              v-else-if="stdDetected >= 3 && qpcr!.standard.used < 3"
              class="note note-warn m-0"
            >
              <span class="note-tag">Warning</span>Only
              {{ qpcr!.standard.used }} point(s) are in the linear, quantifiable
              range (see the standard-curve note above); start the series higher
              or use smaller dilution steps.
            </p>
            <p class="text-muted m-0 text-[13px]">
              Each point is the same reaction run from a
              {{ qpcrOpts.dilutionFactor }}-fold dilution. Carried-over
              inhibitors are diluted with the template; hollow points fell
              outside the linear range at either end and were not fitted.
            </p>
          </div>

          <!-- Amplification -->
          <div v-if="!qOn" class="glass card">
            <h2 class="panel-h">Amplification (SYBR-style signal)</h2>
            <a href="#how-amp" class="help-link ul">How to read this</a>
            <AmpChart
              :data="chartData"
              :threshold="result.kinetics!.threshold"
              :ct="result.kinetics!.ct"
              aria-label="Product concentration per cycle; the table above lists final amounts"
            />
            <p class="text-muted m-0 text-[13px]">
              Signal = double-stranded product (template excluded, like a
              baseline-subtracted qPCR trace). Ct is where the total crosses an
              assumed detection threshold of
              {{ result.kinetics!.threshold }} ng/µL; real thresholds are
              instrument-specific, so compare Ct values between runs here rather
              than with your cycler.
            </p>
          </div>

          <!-- Gradient -->
          <div v-if="gradient" class="glass card">
            <h2 class="panel-h">Annealing gradient</h2>
            <a href="#how-variants" class="help-link ul">How to read this</a>
            <ClientOnly>
              <GelCanvas
                :lanes="gradientLanes"
                :migration="migration"
                :intensity="dnaStainIntensity"
                :format-size="formatBp"
                :theme="gelOpts.theme"
                :aria-label="`Gradient gel with ${gradient.length} lanes from ${gradient[0]!.annealC} to ${gradient.at(-1)!.annealC} °C`"
              />
            </ClientOnly>
            <XYChart
              :series="gradientSeries"
              x-label="Annealing temperature, °C"
              y-label="Product, ng"
              :format-x="(v: number) => `${v.toFixed(1)} °C`"
              :format-y="(v: number) => `${v.toPrecision(3)} ng`"
              aria-label="Target and other products against annealing temperature"
            />
            <p v-if="gradientBest" class="m-0 text-[14.5px]">
              Best lane: <strong>{{ gradientBest.annealC }} °C</strong> ({{
                ng(gradientBest.targetNg)
              }}
              target, {{ ng(gradientBest.otherNg) }} other products) — the
              highest temperature that keeps ≥ 80 % of the best target yield,
              with other products below 10 % of the target.
            </p>
            <p class="text-muted m-0 text-[13px]">
              Each lane is the same reaction at one annealing temperature, as on
              a gradient block. Lanes load {{ gelOpts.loadUl }} µL, as in the
              gel below.
            </p>
          </div>

          <!-- Gel -->
          <div class="glass card">
            <div class="flex flex-wrap items-center justify-between gap-3">
              <h2 class="panel-h">Agarose gel</h2>
            <a href="#how-gel" class="help-link ul">How to read this</a>
              <div class="flex flex-wrap items-center gap-3 text-[13px]">
                <label class="inline-flex items-center gap-2">
                  Agarose
                  <select v-model.number="gelOpts.percent" class="mini">
                    <option v-for="p in [0.7, 1, 1.5, 2]" :key="p" :value="p">
                      {{ p }} %
                    </option>
                  </select>
                </label>
                <label class="inline-flex items-center gap-2">
                  Ladder
                  <select v-model="gelOpts.ladder" class="mini">
                    <option v-for="l in LADDERS" :key="l.id" :value="l.id">
                      {{ l.label }}
                    </option>
                  </select>
                </label>
                <label class="inline-flex items-center gap-2">
                  Load
                  <select v-model.number="gelOpts.loadUl" class="mini">
                    <option v-for="v in [2, 5, 10, 20]" :key="v" :value="v">
                      {{ v }} µL
                    </option>
                  </select>
                </label>
                <div
                  class="toggle-group"
                  role="group"
                  aria-label="Gel image style"
                >
                  <button
                    type="button"
                    :aria-pressed="gelOpts.theme === 'uv'"
                    @click="gelOpts.theme = 'uv'"
                  >
                    UV
                  </button>
                  <button
                    type="button"
                    :aria-pressed="gelOpts.theme === 'inverted'"
                    @click="gelOpts.theme = 'inverted'"
                  >
                    Inverted
                  </button>
                </div>
              </div>
            </div>
            <ClientOnly>
              <GelCanvas
                :lanes="gelLanes"
                :migration="migration"
                :intensity="dnaStainIntensity"
                :format-size="formatBp"
                :theme="gelOpts.theme"
                :aria-label="gelAria"
              />
              <template #fallback>
                <div class="h-[380px] rounded-[14px] bg-[#0e1012]" />
              </template>
            </ClientOnly>
            <p class="text-muted m-0 text-[13px]">
              Lanes load {{ gelOpts.loadUl }} µL of the {{ form.volumeUl }} µL
              reaction. NTC = the same reaction without template. Faint smear at
              the bottom: unused primers. Band brightness follows mass and
              saturates above ~100 ng; positions follow log(size) within the
              gel's resolving range.
            </p>
          </div>
        </template>
      </div>
    </div>

    <!-- ===================== How the model works ===================== -->
    <article id="how" class="how flex flex-col border-line mt-8 border-t pt-16">
      <h2 class="h2">How the model works</h2>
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
        four bases in; see the validation below). Mismatch type and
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

      <h3 id="benchmarks">Thermodynamics benchmarks</h3>
      <p>
        Errors of this implementation against reference implementations of the
        same published models. Every number in this table is recomputed by the
        test suite from reference data generated with Primer3 and Biopython, so
        the page cannot claim more than the code delivers. Agreement with
        Primer3 shows the parameters and algorithm are implemented correctly. It
        is <em>not</em> agreement with experiment; for that, see the comparison
        with {{ MEASURED_TM_BENCHMARK.n }} measured melting temperatures under
        <a href="#validation" class="ul">Validation against published data</a>.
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
        <a href="#validation" class="ul">Validation against published data</a>.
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

      <h3 id="how-sensitivity">10 · Which numbers to trust: sensitivity</h3>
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
  </section>

</template>

<script setup lang="ts">
import { EXAMPLES } from "~/utils/pcr/examples";
import { POLYMERASES, type Protocol } from "~/utils/pcr/kinetics";
import { massFromCopies, reverseComplement } from "~/utils/pcr/sequence";
import {
  DEFAULT_PROTOCOL,
  QPCR_PRESET,
  type RtOptions,
  type SimulationInput,
  type SimulationResult,
} from "~/utils/pcr/simulate";
import { runAll, type GradientLane, type RunResult } from "~/utils/pcr/run";
import { TECHNICAL_SD_CQ, type MonteCarloResult } from "~/utils/pcr/stochastic";
import type { QpcrResult } from "~/utils/pcr/run";
import {
  standardCurveWarnings,
  suggestProbe,
  type Chemistry,
} from "~/utils/pcr/qpcr";
import type { WorkerReply } from "~/utils/pcr/worker";
import SENSITIVITY from "~/data/sensitivity.json";
import MISMATCH_FIT from "~/data/mismatch-fit.json";
const sensMu = (p: string, o: string) =>
  (SENSITIVITY.morris as Record<string, any>[]).find((m) => m.param === p)![o]
    .muStar as number;
const sensCqMax = Math.max(
  ...(SENSITIVITY.morris as Record<string, any>[]).map((m) => m.cq.muStar),
);
const sensDominant = [
  { label: "Annealing above the primer Tm (ΔCq, 68 vs 60 °C)", param: "Primer capture rate", mu: sensMu("kCapture", "dCqTa") },
  { label: "Cq at 1 mM Mg²⁺", param: "Mg²⁺ dependence of the enzyme", mu: sensMu("mgKMm", "cqLowMg") },
  { label: "Cq shift from an inhibitor", param: "Enzyme excess", mu: sensMu("enzymeExcessK", "dCqInhib") },
  { label: "No-template Cq of primer dimers (no hot start)", param: "Set-up dimer seeding", mu: sensMu("dimerSetupEps", "dimerNtc") },
];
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
const signed = (v: number) => `${v >= 0 ? "+" : "−"}${Math.abs(v).toFixed(2)}`;
const dilutionMeans = {
  model:
    DILUTION_BENCHMARK.reduce((s, r) => s + r.modelMae, 0) /
    DILUTION_BENCHMARK.length,
  ideal:
    DILUTION_BENCHMARK.reduce((s, r) => s + r.idealMae, 0) /
    DILUTION_BENCHMARK.length,
  e100:
    DILUTION_BENCHMARK.reduce((s, r) => s + r.e100Mae, 0) /
    DILUTION_BENCHMARK.length,
  e90:
    DILUTION_BENCHMARK.reduce((s, r) => s + r.e90Mae, 0) /
    DILUTION_BENCHMARK.length,
  mak2:
    DILUTION_BENCHMARK.reduce((s, r) => s + r.mak2Mae, 0) /
    DILUTION_BENCHMARK.length,
  winsMak2: DILUTION_BENCHMARK.filter((r) => r.modelMae < r.mak2Mae).length,
  winsE100: DILUTION_BENCHMARK.filter((r) => r.modelMae < r.e100Mae).length,
  winsE90: DILUTION_BENCHMARK.filter((r) => r.modelMae < r.e90Mae).length,
};
import {
  LADDERS,
  agaroseMigration,
  dnaStainIntensity,
  formatBp,
} from "~/utils/gel/agarose";
import type { GelBand, GelLane } from "~/utils/gel/render";
import type { ChartSeries } from "~/components/pcr/AmpChart.vue";
import type { XYSeries } from "~/components/pcr/XYChart.vue";

const pcrDescription =
  "Simulate a PCR in your browser: primer thermodynamics, every product the primers can make, cycle-by-cycle amplification, qPCR curves and a gel, validated against published data.";
useSeoMeta({
  title: "PCRsim · PCR and qPCR simulator",
  description: pcrDescription,
  ogTitle: "PCRsim · PCR and qPCR simulator",
  ogDescription: pcrDescription,
});
useHead({
  script: [
    {
      type: "application/ld+json",
      innerHTML: JSON.stringify({
        "@context": "https://schema.org",
        "@type": "SoftwareApplication",
        name: "PCRsim",
        applicationCategory: "ScientificApplication",
        operatingSystem: "Any (runs in a web browser)",
        offers: { "@type": "Offer", price: 0, priceCurrency: "EUR" },
        author: { "@type": "Person", name: "Martin Sivák" },
        license: "https://opensource.org/licenses/MIT",
        url: "https://pcrsim.martin-sivak.com/",
        description: pcrDescription,
      }),
    },
  ],
});

// ---- Form state ------------------------------------------------------------------
const ex0 = EXAMPLES[0]!;
const form = reactive<SimulationInput>({
  template: ex0.template,
  forward: ex0.forward,
  reverse: ex0.reverse,
  circular: false,
  templateAmount: 1e4,
  templateUnit: "copies",
  moleculeLengthBp: undefined,
  protocol: { ...DEFAULT_PROTOCOL },
  volumeUl: 50,
  primerUm: 0.5,
  dntpUm: 200,
  mgMm: 1.5,
  monovalentMm: 50,
  polymeraseId: "taq",
  hotStart: false,
  units: 1.25,
  dmsoPct: 0,
  templateFragmentBp: undefined,
  extraPairs: [],
  rt: null,
});
// Protocol variants kept outside SimulationInput (UI state)
const variants = reactive({
  rt: false,
  rtPriming: "gene-specific" as RtOptions["priming"],
  rtEfficiencyPct: 50,
  rtCopiesPerNg: null as number | null,
  touchdown: false,
  tdStartC: 66,
  tdStepC: 1,
  tdEvery: 1,
  nested: false,
  outerForward: "",
  outerReverse: "",
  round1Cycles: 20,
  transferUl: 1,
  gradient: false,
  gradFromC: 50,
  gradToC: 68,
  gradLanes: 8,
});
function addPair() {
  form.extraPairs!.push({
    name: `Pair ${form.extraPairs!.length + 2}`,
    forward: "",
    reverse: "",
  });
}
function removePair(i: number) {
  form.extraPairs!.splice(i, 1);
}
function loadMultiplexExample() {
  const a = EXAMPLES[0]!;
  const g = EXAMPLES[1]!;
  const body = (t: string) => t.split("\n").slice(1).join("");
  form.template = `>ACTB fraction=0.5\n${body(a.template)}\n>GAPDH fraction=0.5\n${body(g.template)}`;
  form.forward = a.forward;
  form.reverse = a.reverse;
  form.extraPairs = [{ name: "GAPDH", forward: g.forward, reverse: g.reverse }];
}
function loadNestedExample() {
  const a = EXAMPLES[0]!;
  const seq = a.template.split("\n").slice(1).join("");
  loadExample("actb");
  // Outer primers designed with this model (Tm ≈ 61 °C, no 3'-anchored
  // dimers with the inner pair, 377 bp outer product); not validated.
  void seq;
  variants.outerForward = "CGCGAGAAGATGACCCAGAT";
  variants.outerReverse = "TCGTAGCTCTTCTCCAGGGA";
  variants.nested = true;
}
// Settings kept outside SimulationInput (UI units)
const opts = reactive({ inhibitorPct: 100, replicates: 0 });
// Real-time PCR settings (off = end-point PCR)
const qpcrOpts = reactive({
  enabled: false,
  chemistry: "sybr" as Chemistry,
  probe: "",
  probeUm: 0.25,
  dilutionFactor: 10,
  points: 6,
});

function loadExample(id: string) {
  const e = EXAMPLES.find((x) => x.id === id)!;
  form.template = e.template;
  form.forward = e.forward;
  form.reverse = e.reverse;
  form.circular = false;
  form.extraPairs = [];
  variants.nested = false;
}

function onPolymerase() {
  const p = POLYMERASES.find((x) => x.id === form.polymeraseId)!;
  form.units = +((p.defaultUnitsPer50Ul * form.volumeUl) / 50).toFixed(2);
  form.hotStart = p.hotStart;
}

const protocolFields: {
  key: keyof Protocol;
  label: string;
  unit: string;
  min: number;
  max: number;
  step: number;
}[] = [
  {
    key: "annealC",
    label: "Annealing",
    unit: "°C",
    min: 30,
    max: 75,
    step: 0.5,
  },
  {
    key: "annealS",
    label: "Annealing time",
    unit: "s",
    min: 1,
    max: 120,
    step: 1,
  },
  {
    key: "extendS",
    label: "Extension time",
    unit: "s",
    min: 1,
    max: 600,
    step: 1,
  },
  { key: "cycles", label: "Cycles", unit: "", min: 1, max: 60, step: 1 },
  {
    key: "denatureC",
    label: "Denaturation",
    unit: "°C",
    min: 90,
    max: 99,
    step: 0.5,
  },
  {
    key: "denatureS",
    label: "Denaturation time",
    unit: "s",
    min: 1,
    max: 120,
    step: 1,
  },
  {
    key: "initialDenatureS",
    label: "Initial denaturation",
    unit: "s",
    min: 0,
    max: 900,
    step: 5,
  },
];

type NumKey =
  | "mgMm"
  | "primerUm"
  | "dntpUm"
  | "monovalentMm"
  | "volumeUl"
  | "units"
  | "dmsoPct";
const reactionFields: {
  key: NumKey;
  label: string;
  unit: string;
  min: number;
  max: number;
  step: number;
}[] = [
  { key: "mgMm", label: "Mg²⁺", unit: "mM", min: 0, max: 10, step: 0.1 },
  {
    key: "primerUm",
    label: "Each primer",
    unit: "µM",
    min: 0.01,
    max: 5,
    step: 0.05,
  },
  {
    key: "dntpUm",
    label: "Each dNTP",
    unit: "µM",
    min: 10,
    max: 1000,
    step: 10,
  },
  {
    key: "monovalentMm",
    label: "K⁺/Na⁺",
    unit: "mM",
    min: 0,
    max: 200,
    step: 5,
  },
  { key: "volumeUl", label: "Volume", unit: "µL", min: 5, max: 100, step: 5 },
  { key: "units", label: "Polymerase", unit: "U", min: 0, max: 10, step: 0.05 },
  { key: "dmsoPct", label: "DMSO", unit: "%", min: 0, max: 10, step: 0.5 },
];

// ---- Simulation (debounced) ------------------------------------------------------
const snapshot = () => JSON.parse(JSON.stringify(form)) as SimulationInput;
const sanitize = (i: SimulationInput): SimulationInput => {
  const num = (v: unknown, d: number) =>
    typeof v === "number" && Number.isFinite(v) ? v : d;
  const p = i.protocol;
  return {
    ...i,
    templateAmount: Math.max(0, num(i.templateAmount, 0)),
    moleculeLengthBp: num(i.moleculeLengthBp, 0) || undefined,
    volumeUl: Math.max(1, num(i.volumeUl, 50)),
    primerUm: Math.max(0.001, num(i.primerUm, 0.5)),
    dntpUm: Math.max(1, num(i.dntpUm, 200)),
    mgMm: Math.max(0, num(i.mgMm, 1.5)),
    monovalentMm: Math.max(0, num(i.monovalentMm, 50)),
    units: Math.max(0, num(i.units, 1.25)),
    hotStart: !!i.hotStart,
    dmsoPct: Math.min(20, Math.max(0, num(i.dmsoPct, 0))),
    templateFragmentBp:
      num(i.templateFragmentBp, 0) > 0
        ? num(i.templateFragmentBp, 0)
        : undefined,
    inhibitorActivity: Math.min(
      1,
      Math.max(0, num(opts.inhibitorPct, 100) / 100),
    ),
    extraPairs: (i.extraPairs ?? [])
      .filter((x) => x.forward.trim() && x.reverse.trim())
      .map((x) => ({
        ...x,
        primerUm: num(x.primerUm, 0) > 0 ? num(x.primerUm, 0) : undefined,
      })),
    rt: variants.rt
      ? {
          priming: variants.rtPriming,
          efficiency: Math.min(
            1,
            Math.max(0, num(variants.rtEfficiencyPct, 50) / 100),
          ),
          copiesPerNg:
            num(variants.rtCopiesPerNg, 0) > 0
              ? num(variants.rtCopiesPerNg, 0)
              : undefined,
        }
      : null,
    protocol: {
      initialDenatureS: Math.max(0, num(p.initialDenatureS, 120)),
      denatureC: num(p.denatureC, 95),
      denatureS: Math.max(0, num(p.denatureS, 30)),
      annealC: num(p.annealC, 58),
      annealS: Math.max(0.1, num(p.annealS, 30)),
      extendC: num(p.extendC, 72),
      extendS: Math.max(0, num(p.extendS, 30)),
      cycles: Math.min(80, Math.max(1, Math.round(num(p.cycles, 30)))),
      touchdown: variants.touchdown
        ? {
            startC: num(variants.tdStartC, num(p.annealC, 58) + 8),
            stepC: Math.max(0.1, num(variants.tdStepC, 1)),
            everyCycles: Math.max(1, Math.round(num(variants.tdEvery, 1))),
          }
        : null,
    },
  };
};

const request = () => ({
  input: sanitize(snapshot()),
  replicates: opts.replicates,
  nested:
    variants.nested && variants.outerForward && variants.outerReverse
      ? {
          outerForward: variants.outerForward,
          outerReverse: variants.outerReverse,
          round1Cycles: Math.min(
            60,
            Math.max(1, Number(variants.round1Cycles) || 20),
          ),
          transferUl: Math.max(0.01, Number(variants.transferUl) || 1),
        }
      : null,
  gradient: variants.gradient
    ? {
        fromC: Number(variants.gradFromC) || 50,
        toC: Number(variants.gradToC) || 68,
        lanes: Math.min(12, Math.max(2, Number(variants.gradLanes) || 8)),
      }
    : null,
  qpcr: qpcrOpts.enabled
    ? {
        chemistry: qpcrOpts.chemistry,
        probe: qpcrOpts.probe,
        probeUm: Math.max(0.01, Number(qpcrOpts.probeUm) || 0.25),
        dilution:
          qpcrOpts.dilutionFactor > 1
            ? { factor: qpcrOpts.dilutionFactor, points: qpcrOpts.points }
            : null,
      }
    : null,
});

// First result is computed synchronously (also during prerendering)
const first = runAll(request());
const result = shallowRef<SimulationResult>(first.main);
const ntc = shallowRef<SimulationResult | null>(first.ntc);
const mc = shallowRef<MonteCarloResult | null>(first.mc);
const qpcr = shallowRef<QpcrResult | null>(first.qpcr);
const round1 = shallowRef<SimulationResult | null>(first.round1 ?? null);
const gradient = shallowRef<GradientLane[] | null>(first.gradient ?? null);
// Timing is only shown for client runs (server and client timings differ)
const lastMs = ref<number | null>(null);
const busy = ref(false);
function apply(r: RunResult) {
  result.value = r.main;
  ntc.value = r.ntc;
  mc.value = r.mc;
  qpcr.value = r.qpcr;
  round1.value = r.round1 ?? null;
  gradient.value = r.gradient ?? null;
  lastMs.value = r.ms;
}

// Later runs go to a Web Worker so the page never freezes. A new request
// while one is running terminates the stale job instead of queueing it.
let worker: Worker | null = null;
let jobId = 0;
function createWorker(): Worker | null {
  try {
    const w = new Worker(
      new URL("../utils/pcr/worker.ts", import.meta.url),
      {
        type: "module",
      },
    );
    w.onmessage = (e: MessageEvent<WorkerReply>) => {
      if (e.data.id !== jobId) return;
      busy.value = false;
      if (e.data.result) apply(e.data.result);
    };
    w.onerror = () => {
      w.terminate();
      worker = null;
      busy.value = false;
    };
    return w;
  } catch {
    return null;
  }
}
onMounted(() => {
  worker = createWorker();
});

let timer: ReturnType<typeof setTimeout> | undefined;
function schedule() {
  clearTimeout(timer);
  timer = setTimeout(() => {
    const req = request();
    if (!worker) {
      apply(runAll(req));
      return;
    }
    if (busy.value) {
      worker.terminate();
      worker = createWorker();
      if (!worker) return apply(runAll(req));
    }
    jobId++;
    busy.value = true;
    worker.postMessage({ id: jobId, ...JSON.parse(JSON.stringify(req)) });
  }, 200);
}
watch([form, opts, qpcrOpts, variants], schedule, { deep: true });

function applyQpcrPreset() {
  form.protocol = { ...QPCR_PRESET.protocol };
  form.volumeUl = QPCR_PRESET.volumeUl;
  form.primerUm = QPCR_PRESET.primerUm;
  onPolymerase();
}

const probeSuggestion = ref<string | null>(null);
function suggest() {
  const r = result.value;
  const t = r.products.find(
    (p) => p.kind === "target" && p.sequence && p.product,
  );
  if (!t || !r.primers || !r.salt) {
    probeSuggestion.value = "No target amplicon to place a probe in.";
    return;
  }
  const sug = suggestProbe(
    t.sequence!,
    [
      r.primers[t.product!.fwd.primer]!.length,
      r.primers[t.product!.rev.primer]!.length,
    ],
    r.primers.map((p) => p.tm),
    r.salt,
    qpcrOpts.probeUm,
  );
  if (!sug) {
    probeSuggestion.value = "No window in the amplicon meets the probe rules.";
    return;
  }
  qpcrOpts.probe = sug.seq;
  probeSuggestion.value = `Suggested from the model (Tm ${sug.tm.toFixed(1)} °C, ${sug.strand === "+" ? "top" : "bottom"} strand). Not experimentally validated.`;
}
onBeforeUnmount(() => {
  clearTimeout(timer);
  worker?.terminate();
});

// ---- Derived views ------------------------------------------------------------------
const levelLabel = { error: "Problem", warn: "Warning", info: "Note" } as const;
const kindLabel = {
  target: "Target",
  "off-target": "Off-target",
  "primer-dimer": "Primer dimer",
} as const;

const templateInfo = computed(() => {
  const ts = result.value.templates;
  if (!ts?.length) return "";
  if (ts.length > 1)
    return `Mixture of ${ts.length} templates: ${ts.map((t) => `${t.name} ${Math.round(t.fraction * 100)} %`).join(", ")}`;
  const t = result.value.template!;
  return `${t.seq.length.toLocaleString("en")} bp${t.name ? ` · ${t.name}` : ""}`;
});
const polymerase = computed(
  () => POLYMERASES.find((p) => p.id === form.polymeraseId)!,
);

const target = computed(() =>
  result.value.products.find((p) => p.kind === "target"),
);
const visibleProducts = computed(() =>
  result.value.products.filter((p) => p.kind === "target" || p.massNg >= 0.01),
);
const hiddenProducts = computed(
  () => result.value.products.length - visibleProducts.value.length,
);

const summary = computed(() => {
  const r = result.value;
  const k = r.kinetics!;
  const t = target.value;
  const q = qpcrOpts.enabled ? qpcr.value : null;
  const offMass = r.products
    .filter((p) => p.kind !== "target")
    .reduce((s, p) => s + p.massNg, 0);
  const eff = t ? k.amplicons[r.products.indexOf(t)]!.earlyEfficiency : 0;
  return [
    {
      label: "Target",
      value: t ? `${t.length} bp` : "none",
      note: t ? ng(t.massNg) : "no intended product",
    },
    {
      label: q ? "Cq" : "Ct",
      value: (q ? q.cq : k.ct) != null ? (q ? q.cq! : k.ct!).toFixed(1) : "—",
      note: q
        ? q.cq != null
          ? q.chemistry === "probe"
            ? "probe signal"
            : "SYBR, all products"
          : "not reached"
        : k.ct != null
          ? "total signal"
          : "not reached",
    },
    {
      label: "Efficiency",
      value: t ? `${Math.round(eff * 100)} %` : "—",
      note: "early cycles, target",
    },
    {
      label: "Other products",
      value: ng(offMass),
      note: "off-target + dimers",
    },
    {
      label: "Error-free",
      value:
        t?.errorFree != null && t.doublings
          ? `${Math.round(t.errorFree * 100)} %`
          : "—",
      note: t?.doublings
        ? `of target molecules, ${t.doublings.toFixed(0)} doublings`
        : "no target",
    },
    {
      label: "Free Mg²⁺",
      value: `${k.cycles.at(-1)!.mgFreeMm.toFixed(2)} mM`,
      note: `at the end (start ${k.cycles[0]!.mgFreeMm.toFixed(2)})`,
    },
  ];
});

const diagnostics = computed(() => {
  const r = result.value;
  const t = target.value;
  const k = r.kinetics;
  if (!t || !k) return [];
  const ft = t.features;
  const i = r.products.indexOf(t);
  const last = k.cycles.at(-1)!;
  const p = form.protocol;
  const pct = (x: number) => `${Math.round(x * 100)} %`;
  const rows: { label: string; value: string; note: string }[] = [];
  if (ft) {
    rows.push({
      label: "Denaturation",
      value: `${pct(ft.denature)} melts`,
      note: `At plateau concentration; strands separate at ≈ ${ft.domainTm.toFixed(1)} °C (melt model) vs ${p.denatureC} °C, more easily early in the run`,
    });
    rows.push({
      label: "Primer sites",
      value: ft.siteLoss > 0.005 ? `−${pct(ft.siteLoss)} priming` : "open",
      note:
        ft.siteDG != null && ft.siteDG < -1
          ? `Template structure at a site, ΔG ${ft.siteDG.toFixed(1)} kcal/mol at ${p.annealC} °C`
          : "No significant template structure at the primer sites",
    });
    const pause = Math.max(ft.pauseA, ft.pauseB);
    rows.push({
      label: "Structure stalls",
      value:
        pause < 0.05
          ? "none"
          : `${pause < 10 ? pause.toFixed(1) : Math.round(pause)} s/strand`,
      note:
        ft.worstHairpinDG != null && ft.worstHairpinDG < -1
          ? `Strongest hairpin in the amplicon: ΔG ${ft.worstHairpinDG.toFixed(1)} kcal/mol at ${p.extendC} °C`
          : t.length > 2000
            ? "Not scanned (amplicon > 2 kb)"
            : "No stable hairpin at the extension temperature",
    });
    if (ft.integrity < 1)
      rows.push({
        label: "Template integrity",
        value: `${(ft.integrity * 100).toPrecision(2)} % intact`,
        note: `Fragments of ~${form.templateFragmentBp} bp vs a ${t.length} bp amplicon`,
      });
  }
  rows.push({
    label: "Extension",
    value: `${pct(k.amplicons[i]!.extensionCompletion)} finish`,
    note: `${polymerase.value.label}, ${p.extendS} s per cycle`,
  });
  rows.push({
    label: "Polymerase at the end",
    value: `${pct(last.enzymeActivity)} active`,
    note: `Heat inactivation; capacity factor ${last.capacity.toFixed(2)} in the last cycle`,
  });
  rows.push({
    label: "Reagents left",
    value: `primers ${pct(Math.min(...last.primerFraction))}, dNTPs ${pct(last.dntpFraction)}`,
    note: `Pyrophosphate ${last.ppiUm.toFixed(0)} µM; free Mg²⁺ ${k.cycles[0]!.mgFreeMm.toFixed(2)} → ${last.mgFreeMm.toFixed(2)} mM`,
  });
  return rows;
});

const primerLabel = (i: number) => {
  const r = result.value;
  const n = Math.floor(i / 2);
  const role = i % 2 === 0 ? "Forward" : "Reverse";
  return (r.pairs?.length ?? 1) > 1 ? `${role} · ${r.pairs![n]!.name}` : role;
};

const structures = computed(() => {
  const r = result.value;
  if (!r.primers) return [];
  const out: { title: string; dG: number; diagram: string[] }[] = [];
  const names = ["Forward", "Reverse"];
  r.primers.forEach((p, i) => {
    if (p.hairpin && p.hairpin.dG < 0)
      out.push({
        title: `${names[i]} hairpin`,
        dG: p.hairpin.dG,
        diagram: p.hairpin.diagram,
      });
    if (p.selfDimer.any && p.selfDimer.any.dG < -3)
      out.push({
        title: `${names[i]} self-dimer`,
        dG: p.selfDimer.any.dG,
        diagram: p.selfDimer.any.diagram,
      });
  });
  const c = r.pair?.crossDimer.any;
  if (c && c.dG < -3)
    out.push({ title: "Forward × reverse", dG: c.dG, diagram: c.diagram });
  return out;
});

// ---- qPCR views ----------------------------------------------------------------
const qOn = computed(() => qpcrOpts.enabled && qpcr.value != null);
const allWarnings = computed(() => {
  const w = [...result.value.warnings];
  const q = qOn.value ? qpcr.value! : null;
  if (q?.probeError) w.push({ level: "warn", text: `Probe: ${q.probeError}` });
  if (q?.probe) w.push(...q.probe.warnings);
  if (q?.standard) w.push(...standardCurveWarnings(q.standard, q.ntcCq));
  if (q?.chemistry === "sybr" && q.ntcCq != null)
    w.push({
      level: "warn",
      text: `The no-template control crosses the threshold at Cq ${q.ntcCq.toFixed(1)} (primer dimers): SYBR signal is not specific.`,
    });
  const order = { error: 0, warn: 1, info: 2 } as const;
  return w.sort((a, b) => order[a.level] - order[b.level]);
});

const qpcrChart = computed<ChartSeries[]>(() => {
  const q = qpcr.value!;
  const pct = q.chemistry === "probe" ? 100 : 1;
  const out: ChartSeries[] =
    q.chemistry === "sybr"
      ? [...chartData.value]
      : [
          {
            key: "probe",
            label: "Probe (% cleaved)",
            color: "var(--series-1)",
            values: q.signal.map((v) => v * pct),
          },
        ];
  if (q.ntcSignal && Math.max(...q.ntcSignal) > 0)
    out.push({
      key: "ntc",
      label: "No-template control",
      color: "var(--muted)",
      dash: "2 3",
      values: q.ntcSignal.map((v) => v * pct),
    });
  return out;
});

const meltSeries = computed<XYSeries[]>(() => {
  const m = qpcr.value?.melt;
  if (!m) return [];
  const colors = {
    target: "var(--series-1)",
    "off-target": "var(--series-2)",
    "primer-dimer": "var(--series-3)",
  } as Record<string, string>;
  const out: XYSeries[] = [];
  if (m.perProduct.length > 1)
    out.push({
      key: "total",
      label: "Whole reaction",
      color: "var(--ink)",
      points: m.t.map((t, i) => [t, m.total[i]!]),
    });
  m.perProduct.forEach((p, j) =>
    out.push({
      key: `p${j}`,
      label: `${kindLabel[p.kind as keyof typeof kindLabel]} ${p.length} bp`,
      color: colors[p.kind] ?? "var(--muted)",
      dash: m.perProduct.length > 1 ? "4 3" : undefined,
      points: m.t.map((t, i) => [t, p.values[i]!]),
    }),
  );
  const n = qpcr.value?.ntcMelt;
  if (n) {
    // NTC on the same scale: its derivative relative to the reaction's maximum
    out.push({
      key: "ntc",
      label: "No-template control",
      color: "var(--muted)",
      dash: "2 3",
      points: n.t.map((t, i) => [t, n.total[i]! * ntcMeltScale.value]),
    });
  }
  return out;
});
// NTC melt is normalised to its own maximum; rescale by the ratio of dsDNA mass
const ntcMeltScale = computed(() => {
  const main = result.value.products.reduce((s, p) => s + p.massNg, 0);
  const n = ntc.value?.products.reduce((s, p) => s + p.massNg, 0) ?? 0;
  return main > 0 ? Math.min(1, n / main) : 1;
});
const meltMarkers = computed(() =>
  (qpcr.value?.melt?.peaks ?? []).map((p) => {
    const m = qpcr.value!.melt!;
    const i = m.t.findIndex((t) => t >= p.t);
    return {
      x: p.t,
      y: m.total[Math.max(0, i)]!,
      label: `${p.t.toFixed(1)} °C`,
    };
  }),
);

const stdDetected = computed(
  () => qpcr.value?.standard?.points.filter((p) => p.cq != null).length ?? 0,
);
const stdSeries = computed<XYSeries[]>(() => {
  const sc = qpcr.value?.standard;
  if (!sc) return [];
  const pts = sc.points.filter((p) => p.cq != null && p.copies > 0);
  const out: XYSeries[] = [
    {
      key: "pts",
      label: "Dilutions",
      color: "var(--series-1)",
      kind: "points",
      points: pts.map((p) => [Math.log10(p.copies), p.cq!]),
      hollow: pts.map(
        (_, i) =>
          i < sc.excludedTop - sc.undetectedTop ||
          i >= sc.excludedTop - sc.undetectedTop + sc.used,
      ),
    },
  ];
  if (sc.slope != null && sc.intercept != null) {
    const used = pts
      .slice(
        sc.excludedTop - sc.undetectedTop,
        sc.excludedTop - sc.undetectedTop + sc.used,
      )
      .map((p) => Math.log10(p.copies));
    const lo = Math.min(...used);
    const hi = Math.max(...used);
    out.push({
      key: "fit",
      label: "Fit",
      color: "var(--ink)",
      dash: "4 4",
      points: [
        [lo, sc.slope * lo + sc.intercept],
        [hi, sc.slope * hi + sc.intercept],
      ],
    });
  }
  return out;
});
const sup10Tick = (v: number) =>
  Number.isInteger(+v.toFixed(6)) ? sup10(v) : "";
const sup10 = (v: number) =>
  `10${[...String(Math.round(v))].map((c) => (c === "-" ? "⁻" : "⁰¹²³⁴⁵⁶⁷⁸⁹"[+c])).join("")}`;

// Chart: one series per product kind (+ total when there is more than one)
const chartData = computed<ChartSeries[]>(() => {
  const r = result.value;
  const k = r.kinetics!;
  const V = form.volumeUl || 50;
  const kinds = ["target", "off-target", "primer-dimer"] as const;
  const colors = {
    target: "var(--series-1)",
    "off-target": "var(--series-2)",
    "primer-dimer": "var(--series-3)",
  };
  const series: ChartSeries[] = [];
  const multiplex = (r.pairs?.length ?? 1) > 1;
  const valuesFor = (idx: number[]) =>
    k.cycles.map(
      (c) =>
        idx.reduce(
          (s, i) => s + massFromCopies(c.copies[i]!, r.products[i]!.length),
          0,
        ) / V,
    );
  if (multiplex) {
    const slots = [
      "var(--series-1)",
      "var(--series-4)",
      "var(--series-5)",
      "var(--series-6)",
      "var(--series-7)",
      "var(--series-8)",
    ];
    r.pairs!.forEach((pair, n) => {
      const idx = r.products
        .map((p, i) => (p.kind === "target" && p.pair === n ? i : -1))
        .filter((i) => i >= 0);
      if (idx.length)
        series.push({
          key: `target-${n}`,
          label: `Target ${pair.name}`,
          color: slots[n % slots.length]!,
          values: valuesFor(idx),
        });
    });
  }
  for (const kind of kinds) {
    if (multiplex && kind === "target") continue;
    const idx = r.products
      .map((p, i) => (p.kind === kind ? i : -1))
      .filter((i) => i >= 0);
    if (!idx.length) continue;
    const values = k.cycles.map(
      (c) =>
        idx.reduce(
          (s, i) => s + massFromCopies(c.copies[i]!, r.products[i]!.length),
          0,
        ) / V,
    );
    if (kind !== "target" && Math.max(...values) < 1e-3) continue;
    series.push({
      key: kind,
      label: kindLabel[kind],
      color: colors[kind],
      values,
    });
  }
  if (series.length > 1)
    series.push({
      key: "total",
      label: "Total (what SYBR sees)",
      color: "var(--ink)",
      dash: "4 4",
      values: k.cycles.map((c) => c.signal),
    });
  return series;
});

// Gel
const gelOpts = reactive({
  percent: 1.5,
  ladder: "100bp",
  loadUl: 5,
  theme: "uv" as "uv" | "inverted",
});
const migration = computed(() => agaroseMigration(gelOpts.percent));

function laneFor(
  r: SimulationResult | null,
  label: string,
  opts: { template?: boolean; massNg?: number[]; primerMassNg?: number[] } = {},
): GelLane {
  const bands: GelBand[] = [];
  if (r && !r.errors.length) {
    const masses = opts.massNg ?? r.products.map((p) => p.massNg);
    const f = gelOpts.loadUl / (form.volumeUl || 50);
    r.products.forEach((p, k) => {
      if (masses[k]! * f > 0.05)
        bands.push({
          size: p.length,
          amount: masses[k]! * f,
          smear: p.kind === "primer-dimer" ? 0.15 : 0,
        });
    });
    // unused primers: single-stranded, stain more weakly (×0.5, assumed) and run as a diffuse front
    (opts.primerMassNg ?? r.kinetics!.primerMassNg).forEach((m, i) =>
      bands.push({
        size: r.primers![i]!.length,
        amount: m * f * 0.5,
        smear: 0.5,
      }),
    );
    // DNA template band (not for RNA input or round-2 product carry-over)
    const tLen = form.moleculeLengthBp || r.template!.seq.length;
    const tMass = massFromCopies(r.templateCopies ?? 0, tLen) * f;
    if (opts.template !== false && tMass > 0.05)
      bands.push({
        size: Math.min(tLen, 60000),
        amount: tMass,
        smear: tLen > 60000 ? 0.4 : 0,
      });
  }
  // products of the same size run as one band (e.g. self- and cross-dimers
  // of equal length, or a nested target from two templates)
  const merged = new Map<string, GelBand>();
  for (const b of bands) {
    const key = `${b.size}:${b.smear ?? 0}`;
    const m = merged.get(key);
    if (m) m.amount += b.amount;
    else merged.set(key, { ...b });
  }
  return { label, bands: [...merged.values()] };
}

const gelLanes = computed<GelLane[]>(() => {
  const ladder = LADDERS.find((l) => l.id === gelOpts.ladder)!;
  return [
    {
      label: "Ladder",
      annotate: true,
      bands: ladder.bands.map(([size, amount]) => ({
        size,
        amount, // the ladder is loaded at its recommended amount, not the sample volume
      })),
    },
    ...(round1.value
      ? [
          laneFor(round1.value, "Round 1", { template: !variants.rt }),
          laneFor(result.value, "Round 2", { template: false }),
        ]
      : [laneFor(result.value, "PCR", { template: !variants.rt })]),
    laneFor(ntc.value, "NTC"),
  ];
});
const ladderLane = computed<GelLane>(() => {
  const ladder = LADDERS.find((l) => l.id === gelOpts.ladder)!;
  return {
    label: "Ladder",
    annotate: true,
    bands: ladder.bands.map(([size, amount]) => ({
      size,
      amount,
    })),
  };
});
const gradientLanes = computed<GelLane[]>(() => {
  const g = gradient.value;
  if (!g) return [];
  return [
    ladderLane.value,
    ...g.map((lane) =>
      laneFor(
        result.value,
        `${lane.annealC.toFixed(lane.annealC % 1 ? 1 : 0)}°`,
        {
          template: !variants.rt && !round1.value,
          massNg: lane.massNg,
          primerMassNg: lane.primerMassNg,
        },
      ),
    ),
  ];
});
const gradientSeries = computed<XYSeries[]>(() => {
  const g = gradient.value;
  if (!g) return [];
  return [
    {
      key: "t",
      label: "Target",
      color: "var(--series-1)",
      points: g.map((l) => [l.annealC, l.targetNg]),
    },
    {
      key: "o",
      label: "Other products",
      color: "var(--series-2)",
      points: g.map((l) => [l.annealC, l.otherNg]),
    },
  ];
});
const gradientBest = computed(() => {
  const g = gradient.value;
  if (!g?.length) return null;
  // Highest temperature that keeps ≥ 80 % of the best target yield while other
  // products stay below 10 % of the target: once yield is adequate, favour
  // stringency (the usual way a gradient is read).
  const max = Math.max(...g.map((l) => l.targetNg));
  if (!(max > 0)) return null;
  const strong = g.filter((l) => l.targetNg >= 0.8 * max);
  const clean = strong.filter((l) => l.otherNg <= 0.1 * l.targetNg);
  const pool = clean.length ? clean : strong;
  return pool.reduce((a, b) => (b.annealC > a.annealC ? b : a));
});
const gelAria = computed(() => {
  const ps = visibleProducts.value.filter(
    (p) => p.massNg * (gelOpts.loadUl / form.volumeUl) > 1,
  );
  return `Simulated ${gelOpts.percent}% agarose gel. Ladder, PCR lane${ps.length ? ` with bands at ${ps.map((p) => `${p.length} bp`).join(", ")}` : " without visible bands"}, and no-template control.`;
});

// ---- Formatting --------------------------------------------------------------------
function sci(n: number) {
  if (!Number.isFinite(n)) return "—";
  if (n === 0) return "0";
  if (n < 1000) return n < 10 ? n.toFixed(1) : Math.round(n).toString();
  const e = Math.floor(Math.log10(n));
  return `${(n / 10 ** e).toFixed(1)}×10${[...String(e)].map((c) => "⁰¹²³⁴⁵⁶⁷⁸⁹"[+c]).join("")}`;
}
function ng(v: number) {
  if (v >= 1000) return `${(v / 1000).toFixed(2)} µg`;
  if (v >= 1) return `${v.toFixed(v >= 100 ? 0 : 1)} ng`;
  if (v >= 0.001) return `${(v * 1000).toFixed(v >= 0.1 ? 0 : 1)} pg`;
  return v > 0 ? "< 1 pg" : "0";
}
const ngul = (v: number) =>
  v >= 0.1 ? `${v.toFixed(1)} ng/µL` : `${(v * 1000).toPrecision(2)} pg/µL`;
const benchFmt = (v: number) => (v < 0.005 ? "< 0.01" : v.toFixed(2));
const ciText = (c: readonly number[]) =>
  `${c[0]!.toFixed(2)}–${c[1]!.toFixed(2)}`;
const lowCopyFloor = (() => {
  const sds = LOW_COPY_BENCHMARK.slice(1).map((r) => r.observedSd);
  return [Math.min(...sds).toFixed(2), Math.max(...sds).toFixed(2)];
})();
const dimerRow = (id: string) => BENCHMARKS.find((b) => b.id === id)!;
const dimerBias = dimerRow("homodimerDG").bias.toFixed(2);
const dg = (v?: number) => (v == null ? "none" : v >= 0 ? "> 0" : v.toFixed(1));
</script>

<style scoped>
.help-link {
  font-size: 12.5px;
  color: var(--color-muted, inherit);
  opacity: 0.8;
}
/* Chart palette: first three categorical slots (validated all-pairs, light & dark) */
.pcr {
  --series-1: #2a78d6;
  --series-2: #eb6834;
  --series-3: #1baf7a;
  --series-4: #eda100;
  --series-5: #e87ba4;
  --series-6: #008300;
  --series-7: #4a3aa7;
  --series-8: #e34948;
}
:global(.dark) .pcr {
  --series-1: #3987e5;
  --series-2: #d95926;
  --series-3: #199e70;
  --series-4: #c98500;
  --series-5: #d55181;
  --series-6: #008300;
  --series-7: #9085e9;
  --series-8: #e66767;
}
.pair-row {
  display: flex;
  flex-direction: column;
  gap: 8px;
  padding: 10px;
  border-radius: 12px;
  border: 1px solid var(--line);
}

.stat {
  font-size: clamp(22px, 2.4vw, 30px);
  line-height: 1;
  font-weight: 500;
  letter-spacing: -0.02em;
}
.panel-h {
  margin: 0;
  font-size: 18px;
  font-weight: 500;
  letter-spacing: -0.01em;
}
.field {
  display: flex;
  flex-direction: column;
  gap: 6px;
  min-width: 0;
}
.field-label {
  font-size: 13px;
  color: var(--body);
}
.hint {
  font-size: 12.5px;
  color: var(--muted);
  font-family: var(--font-mono);
  overflow-wrap: anywhere;
}
input:not([type="checkbox"]),
select,
textarea {
  font: inherit;
  font-size: 14px;
  color: var(--ink);
  background: var(--chip);
  border: 1px solid var(--line);
  border-radius: 12px;
  padding: 9px 12px;
  width: 100%;
  min-width: 0;
}
textarea {
  resize: vertical;
  font-family: var(--font-mono);
  font-size: 12.5px;
  line-height: 1.5;
  word-break: break-all;
}
input.mono {
  font-family: var(--font-mono);
  font-size: 13px;
}
input:focus-visible,
select:focus-visible,
textarea:focus-visible {
  outline: 2px solid var(--accent);
  outline-offset: 1px;
}
select.mini {
  width: auto;
  padding: 4px 8px;
  font-size: 13px;
  border-radius: 8px;
}
input[type="checkbox"] {
  accent-color: var(--accent);
  width: 16px;
  height: 16px;
}
.unit-input {
  position: relative;
  display: flex;
}
.unit-input input {
  padding-right: 40px;
}
.unit-input span {
  position: absolute;
  right: 12px;
  top: 50%;
  transform: translateY(-50%);
  font-family: var(--font-mono);
  font-size: 12px;
  color: var(--muted);
  pointer-events: none;
}
.chip-btn {
  font: inherit;
  font-family: var(--font-mono);
  font-size: 12px;
  min-height: 32px;
  padding: 0 12px;
  border-radius: 8px;
  border: 1px solid var(--line);
  background: transparent;
  color: var(--ink);
  cursor: pointer;
}
.chip-btn:hover {
  border-color: var(--line-strong);
}

.note {
  display: flex;
  gap: 10px;
  align-items: baseline;
  font-size: 14.5px;
  line-height: 1.5;
  padding: 10px 12px;
  border-radius: 12px;
  background: var(--chip);
  border-left: 3px solid var(--line-strong);
}
.note-tag {
  flex: 0 0 auto;
  font-family: var(--font-mono);
  font-size: 11px;
  text-transform: uppercase;
  letter-spacing: 0.04em;
  color: var(--muted);
  min-width: 62px;
}
.note-error {
  border-left-color: #d64f55;
}
.note-warn {
  border-left-color: #d9873f;
}
.note-info {
  border-left-color: var(--line);
}

.table-wrap {
  overflow-x: auto;
  margin: 0 -4px;
}
/* A table cut off by the column fades at the edge, so the scroll is visible */
@media (max-width: 1023px) {
  .table-wrap {
    mask-image: linear-gradient(to right, #000 calc(100% - 28px), transparent);
  }
}
table {
  width: 100%;
  border-collapse: collapse;
  font-size: 14px;
  font-variant-numeric: tabular-nums;
}
th,
td {
  text-align: left;
  padding: 8px 10px;
  border-bottom: 1px solid var(--line);
  white-space: nowrap;
  vertical-align: baseline;
}
td.where {
  min-width: 220px;
  white-space: normal;
}
thead th {
  font-family: var(--font-mono);
  font-size: 11.5px;
  font-weight: 500;
  text-transform: uppercase;
  letter-spacing: 0.04em;
  color: var(--muted);
}
tbody th {
  font-weight: 500;
}
.kind {
  display: inline-flex;
  align-items: center;
  gap: 8px;
}
.kind i {
  width: 10px;
  height: 10px;
  border-radius: 3px;
}
.kind-target i {
  background: var(--series-1);
}
.kind-off-target i {
  background: var(--series-2);
}
.kind-primer-dimer i {
  background: var(--series-3);
}

.structures summary {
  cursor: pointer;
  font-size: 14px;
  color: var(--body);
}
.structures[open] {
  display: flex;
  flex-direction: column;
  gap: 12px;
}
pre {
  margin: 0;
  font-family: var(--font-mono);
  font-size: 12px;
  line-height: 1.35;
  overflow-x: auto;
  padding: 10px 12px;
  border-radius: 10px;
  background: var(--chip);
}
pre.wrap {
  white-space: pre-wrap;
  word-break: break-all;
}

.toggle-group {
  display: inline-flex;
  border: 1px solid var(--line);
  border-radius: 8px;
  padding: 2px;
}
.toggle-group button {
  font: inherit;
  font-family: var(--font-mono);
  font-size: 12px;
  padding: 4px 12px;
  border-radius: 6px;
  border: 0;
  background: transparent;
  color: var(--muted);
  cursor: pointer;
}
.toggle-group button[aria-pressed="true"] {
  background: var(--surface);
  box-shadow: 0 0 0 1px var(--line);
  color: var(--ink);
}

.how {
  gap: 12px;
}
/* tables span the full width; running text keeps one readable measure */
.how > p,
.how > ul,
.how > h3,
.how > h2 {
  max-width: 68ch;
}
.how h3 {
  margin: 14px 0 0;
  font-size: 16px;
  font-weight: 500;
}
.how p,
.how li {
  margin: 0;
  color: var(--body);
  font-size: 15.5px;
}
.how ul {
  margin: 0;
  padding-left: 20px;
  display: flex;
  flex-direction: column;
  gap: 8px;
}
.how code {
  font-family: var(--font-mono);
  font-size: 0.88em;
}
.how .eq {
  padding: 10px 14px;
  background: var(--chip);
  border-radius: 12px;
  overflow-x: auto;
}
/* links to cited evidence: quiet underline, accent on hover */
.how a.cite {
  color: inherit;
  text-decoration: underline;
  text-decoration-color: color-mix(in srgb, currentColor 35%, transparent);
  text-underline-offset: 3px;
  text-decoration-thickness: 1px;
}
.how a.cite:hover {
  color: var(--accent);
  text-decoration-color: var(--accent);
}
.bench {
  padding: 10px 14px;
  border-radius: 12px;
  border-left: 3px solid var(--accent);
  background: color-mix(in srgb, var(--accent) 7%, transparent);
}
</style>
