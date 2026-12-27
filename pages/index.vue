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
          <a href="/how-it-works" class="ul">see how it works</a> and <a href="/validation" class="ul">where it is wrong</a>.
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
            <a href="/how-it-works#how-amp" class="help-link ul">How to read this</a>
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
            <a href="/how-it-works#how-structures" class="help-link ul">How to read this</a>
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
            <a href="/how-it-works#how-products" class="help-link ul">How to read this</a>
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
            <a href="/how-it-works#how-variants" class="help-link ul">How to read this</a>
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
            <a href="/how-it-works#how-amp" class="help-link ul">How to read this</a>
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
            <a href="/how-it-works#how-products" class="help-link ul">How to read this</a>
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
            <a href="/how-it-works#how-replicates" class="help-link ul">How to read this</a>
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
            <a href="/how-it-works#how-qpcr" class="help-link ul">How to read this</a>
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
            <a href="/how-it-works#how-qpcr" class="help-link ul">How to read this</a>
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
            <a href="/how-it-works#how-qpcr" class="help-link ul">How to read this</a>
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
            <a href="/how-it-works#how-qpcr" class="help-link ul">How to read this</a>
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
            <a href="/how-it-works#how-amp" class="help-link ul">How to read this</a>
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
            <a href="/how-it-works#how-variants" class="help-link ul">How to read this</a>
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
            <a href="/how-it-works#how-gel" class="help-link ul">How to read this</a>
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
    <nav class="border-line text-muted mt-8 flex flex-wrap gap-x-6 gap-y-2 border-t pt-8 text-[14px]" aria-label="Documentation">
      <a href="/how-it-works" class="ul">How the model works</a>
      <a href="/validation" class="ul">Validation, sensitivity and limitations</a>
    </nav>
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
  ogUrl: "https://pcrsim.martin-sivak.com/",
  twitterTitle: "PCRsim · PCR and qPCR simulator",
  twitterDescription: pcrDescription,
});
useHead({
  link: [{ rel: "canonical", href: "https://pcrsim.martin-sivak.com/" }],
  script: [
    {
      type: "application/ld+json",
      // structured data for search and AI answer engines; the author is the
      // identity martin-sivak.com publishes, so the two are joined
      innerHTML: JSON.stringify({
        "@context": "https://schema.org",
        "@graph": [
          {
            "@type": "WebApplication",
            "@id": "https://pcrsim.martin-sivak.com/#app",
            name: "PCRsim",
            alternateName: "PCR simulator",
            url: "https://pcrsim.martin-sivak.com/",
            description: pcrDescription,
            applicationCategory: "ScientificApplication",
            applicationSubCategory: "PCR and qPCR simulation",
            operatingSystem: "Any (runs in a web browser)",
            isAccessibleForFree: true,
            offers: { "@type": "Offer", price: "0", priceCurrency: "EUR" },
            license: "https://opensource.org/licenses/MIT",
            author: { "@id": "https://martin-sivak.com/#identity" },
            featureList: [
              "Nearest-neighbour thermodynamics of primers, primer dimers and primer-template duplexes",
              "Prediction of every product a primer pair can make, including mismatched and off-target products",
              "Cycle-by-cycle kinetic amplification model",
              "Real-time qPCR curves (SYBR Green and hydrolysis probes), Cq, efficiency and standard curve",
              "Product melt curves and a simulated agarose gel",
              "Monte Carlo replicates at low copy number",
              "Touchdown, gradient, nested, multiplex and RT-PCR protocols",
              "Accuracy validated against published data, recomputed on every build",
            ],
            keywords: "PCR simulator, qPCR simulation, primer design, melting temperature, primer dimer, amplification curve, agarose gel simulation",
            softwareHelp: { "@type": "CreativeWork", url: "https://pcrsim.martin-sivak.com/how-it-works" },
          },
          {
            "@type": "SoftwareSourceCode",
            "@id": "https://pcrsim.martin-sivak.com/#code",
            name: "PCRsim source code",
            codeRepository: "https://github.com/martin-sivak/pcrsim",
            programmingLanguage: "TypeScript",
            license: "https://opensource.org/licenses/MIT",
            identifier: "https://doi.org/10.5281/zenodo.25558734",
            sameAs: "https://doi.org/10.5281/zenodo.25558734",
            targetProduct: { "@id": "https://pcrsim.martin-sivak.com/#app" },
            author: { "@id": "https://martin-sivak.com/#identity" },
          },
          { "@type": "Person", "@id": "https://martin-sivak.com/#identity", name: "Martin Sivák", url: "https://martin-sivak.com" },
        ],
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

</style>
