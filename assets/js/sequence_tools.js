(function (window) {
  'use strict';

  var NT_RE = /^[ACGTURYSWKMBDHVN.\-?\s]+$/i;
  var AA_RE = /^[ABCDEFGHIKLMNPQRSTUVWYZX*.\-?\s]+$/i;
  var BAD_ID_CHAR_RE = /[\s()\[\]{}:;,]/;

  function sanitizeId(raw) {
    var out = (raw || '').replace(/[\s()\[\]{}:;,]+/g, '_').replace(/_+/g, '_').replace(/^_+|_+$/g, '');
    return out || 'seq';
  }

  function guessAlphabet(joinedSeq) {
    var cleaned = (joinedSeq || '').replace(/[?\-.\s*]/g, '').toUpperCase();
    if (!cleaned) return 'Unknown';
    if (/^[ACGTURYSWKMBDHVN]+$/.test(cleaned)) {
      return cleaned.indexOf('U') !== -1 && cleaned.indexOf('T') === -1 ? 'RNA' : 'DNA';
    }
    if (/^[ABCDEFGHIKLMNPQRSTUVWYZX]+$/.test(cleaned)) {
      return 'Protein';
    }
    return 'Mixed';
  }

  function parseFastaRecords(text, allowRawSingle) {
    var trimmed = (text || '').trim();
    if (!trimmed) return { format: 'empty', records: [] };

    // PHYLIP header sniff: two integers on first non-empty line
    var firstLine = trimmed.split(/\r?\n/)[0].trim();
    if (!trimmed.startsWith('>') && /^\d+\s+\d+/.test(firstLine)) {
      var parts = firstLine.split(/\s+/);
      return {
        format: 'phylip',
        phylipCount: parseInt(parts[0], 10),
        phylipLen: parseInt(parts[1], 10),
        records: []
      };
    }

    if (!trimmed.startsWith('>')) {
      if (allowRawSingle && (NT_RE.test(trimmed) || AA_RE.test(trimmed))) {
        return {
          format: 'raw',
          records: [{ rawId: 'query', rest: '', seq: trimmed.replace(/\s+/g, '') }]
        };
      }
      return { format: 'invalid', records: [] };
    }

    var records = [];
    var lines = text.split(/\r?\n/);
    var cur = null;
    for (var i = 0; i < lines.length; i++) {
      var line = lines[i];
      if (line.startsWith('>')) {
        if (cur) records.push(cur);
        var hdr = line.slice(1);
        var m = hdr.match(/^([^ \t]*)([ \t].*)?$/);
        cur = {
          rawId: m ? m[1] : hdr.trim(),
          rest: (m && m[2]) ? m[2] : '',
          seq: ''
        };
      } else if (cur) {
        cur.seq += line.replace(/\s+/g, '');
      }
    }
    if (cur) records.push(cur);
    return { format: 'fasta', records: records };
  }

  function analyzeFasta(text, opts) {
    opts = opts || {};
    var parsed = parseFastaRecords(text, !!opts.allowRawSingle);
    if (parsed.format === 'empty') {
      return { format: 'empty', count: 0 };
    }
    if (parsed.format === 'phylip') {
      return {
        format: 'phylip',
        count: parsed.phylipCount,
        minLen: parsed.phylipLen,
        medianLen: parsed.phylipLen,
        maxLen: parsed.phylipLen,
        aligned: true,
        alphabet: 'PHYLIP'
      };
    }
    if (parsed.format === 'invalid') {
      return { format: 'invalid', count: 0 };
    }

    var records = parsed.records;
    var lengths = [];
    var seen = {};
    var dupCount = 0;
    var badHeaderCount = 0;
    var emptySeqs = 0;
    var questionMarks = 0;
    var sampleChars = [];

    for (var i = 0; i < records.length; i++) {
      var r = records[i];
      var len = r.seq.length;
      lengths.push(len);
      if (len === 0) emptySeqs++;
      if (r.seq.indexOf('?') !== -1) questionMarks++;
      if (sampleChars.length < 40000) sampleChars.push(r.seq.slice(0, 2000));

      var id = r.rawId || '';
      if (!id || BAD_ID_CHAR_RE.test(id)) {
        badHeaderCount++;
      }
      if (id) {
        if (seen[id]) dupCount++;
        seen[id] = (seen[id] || 0) + 1;
      }
    }

    lengths.sort(function (a, b) { return a - b; });
    var minLen = lengths.length ? lengths[0] : 0;
    var maxLen = lengths.length ? lengths[lengths.length - 1] : 0;
    var medianLen = lengths.length ? lengths[Math.floor(lengths.length / 2)] : 0;
    var aligned = records.length > 1 && minLen > 0 && minLen === maxLen;
    var alphabet = guessAlphabet(sampleChars.join(''));

    return {
      format: parsed.format,
      count: records.length,
      minLen: minLen,
      medianLen: medianLen,
      maxLen: maxLen,
      aligned: aligned,
      alphabet: alphabet,
      dupCount: dupCount,
      badHeaderCount: badHeaderCount,
      emptySeqs: emptySeqs,
      questionMarks: questionMarks
    };
  }

  function sanitizeFasta(text) {
    var parsed = parseFastaRecords(text, false);
    if (parsed.format !== 'fasta' || !parsed.records.length) return text;

    var allSeq = parsed.records.map(function (r) { return r.seq.slice(0, 2000); }).join('');
    var alpha = guessAlphabet(allSeq);
    var qRep = alpha === 'Protein' ? 'X' : (alpha === 'DNA' || alpha === 'RNA' ? 'N' : null);

    var seen = {};
    var out = [];
    for (var i = 0; i < parsed.records.length; i++) {
      var r = parsed.records[i];
      var clean = sanitizeId(r.rawId);
      if (seen[clean]) {
        var n = seen[clean] + 1;
        while (seen[clean + '_' + n]) n++;
        seen[clean] = n;
        clean = clean + '_' + n;
      }
      seen[clean] = 1;

      var seq = qRep ? r.seq.replace(/\?/g, qRep) : r.seq;
      var wrapped = seq.match(/.{1,60}/g);
      out.push('>' + clean + r.rest + '\n' + (wrapped ? wrapped.join('\n') : ''));
    }
    return out.join('\n') + '\n';
  }

  function escapeHtml(str) {
    return String(str || '')
      .replace(/&/g, '&amp;')
      .replace(/</g, '&lt;')
      .replace(/>/g, '&gt;')
      .replace(/"/g, '&quot;');
  }

  function attachPreflight(textarea, opts) {
    opts = opts || {};
    if (!textarea || textarea.dataset.ngpPreflightBound) return;
    textarea.dataset.ngpPreflightBound = '1';

    var bar = document.createElement('div');
    bar.className = 'ngp-preflight-bar';
    bar.setAttribute('aria-live', 'polite');
    textarea.insertAdjacentElement('afterend', bar);

    var lastSource = 'textarea';

    function render(text, sourceLabel) {
      var info = analyzeFasta(text, { allowRawSingle: !!opts.singleSequence });
      bar.classList.remove('is-visible', 'has-warning', 'has-error');
      if (info.format === 'empty') {
        bar.innerHTML = '';
        return;
      }
      bar.classList.add('is-visible');

      if (info.format === 'invalid') {
        bar.classList.add('has-error');
        bar.innerHTML =
          '<div class="ngp-preflight-chips">' +
          '<span class="ngp-pf-chip ngp-pf-chip-err"><i class="bi bi-exclamation-triangle-fill"></i> Expected FASTA starting with "&gt;name"</span>' +
          '</div>';
        return;
      }

      if (info.format === 'phylip') {
        bar.innerHTML =
          '<div class="ngp-preflight-chips">' +
          '<span class="ngp-pf-chip ngp-pf-chip-ok"><i class="bi bi-check-circle-fill"></i> PHYLIP</span>' +
          '<span class="ngp-pf-chip">' + info.count + ' sequences</span>' +
          '<span class="ngp-pf-chip">' + info.maxLen + ' sites</span>' +
          '</div>';
        return;
      }

      var chips = [];
      if (sourceLabel) {
        chips.push('<span class="ngp-pf-chip"><i class="bi bi-file-earmark-text"></i> ' + escapeHtml(sourceLabel) + '</span>');
      }
      chips.push(
        '<span class="ngp-pf-chip ngp-pf-chip-ok">' +
        info.count + ' sequence' + (info.count === 1 ? '' : 's') + '</span>'
      );
      var unit = (info.alphabet === 'Protein') ? 'aa' : (info.alphabet === 'DNA' || info.alphabet === 'RNA' ? 'bp' : 'ch');
      chips.push('<span class="ngp-pf-chip">' + escapeHtml(info.alphabet) + '</span>');
      var lenText = info.minLen === info.maxLen
        ? (info.maxLen + ' ' + unit)
        : (info.minLen + '–' + info.maxLen + ' ' + unit + ' (median ' + info.medianLen + ')');
      chips.push('<span class="ngp-pf-chip">' + lenText + '</span>');
      if (info.aligned) {
        chips.push('<span class="ngp-pf-chip ngp-pf-chip-ok"><i class="bi bi-text-left"></i> Aligned</span>');
      }

      var needsSanitize = false;
      var hasError = false;

      if (opts.singleSequence && info.count > 1) {
        hasError = true;
        chips.push('<span class="ngp-pf-chip ngp-pf-chip-err"><i class="bi bi-exclamation-circle-fill"></i> BLAST expects 1 query sequence</span>');
      } else if (!opts.singleSequence && info.count < 3 && info.count > 0) {
        bar.classList.add('has-warning');
        chips.push('<span class="ngp-pf-chip ngp-pf-chip-warn"><i class="bi bi-info-circle-fill"></i> Most trees need &ge;3 sequences</span>');
      }

      if (info.dupCount > 0) {
        needsSanitize = true;
        bar.classList.add('has-warning');
        chips.push('<span class="ngp-pf-chip ngp-pf-chip-warn"><i class="bi bi-exclamation-triangle-fill"></i> ' + info.dupCount + ' duplicate ID' + (info.dupCount === 1 ? '' : 's') + '</span>');
      }
      if (info.badHeaderCount > 0) {
        needsSanitize = true;
        bar.classList.add('has-warning');
        chips.push('<span class="ngp-pf-chip ngp-pf-chip-warn"><i class="bi bi-exclamation-triangle-fill"></i> ' + info.badHeaderCount + ' header' + (info.badHeaderCount === 1 ? '' : 's') + ' with special chars</span>');
      }
      if (info.questionMarks > 0) {
        needsSanitize = true;
        bar.classList.add('has-warning');
        chips.push('<span class="ngp-pf-chip ngp-pf-chip-warn">"?" symbols found</span>');
      }
      if (info.emptySeqs > 0) {
        hasError = true;
        chips.push('<span class="ngp-pf-chip ngp-pf-chip-err">' + info.emptySeqs + ' empty sequence' + (info.emptySeqs === 1 ? '' : 's') + '</span>');
      }
      if (hasError) {
        bar.classList.remove('has-warning');
        bar.classList.add('has-error');
      }

      var actionsHtml = '';
      if (needsSanitize && lastSource === 'textarea' && info.format === 'fasta') {
        actionsHtml =
          '<div class="ngp-preflight-actions">' +
          '<button type="button" class="btn btn-warning btn-sm ngp-pf-sanitize-btn" data-ngp-sanitize="1">' +
          '<i class="bi bi-magic"></i> Sanitize headers' +
          '</button></div>';
      }

      bar.innerHTML = '<div class="ngp-preflight-chips">' + chips.join('') + '</div>' + actionsHtml;
      var btn = bar.querySelector('[data-ngp-sanitize]');
      if (btn) {
        btn.addEventListener('click', function () {
          textarea.value = sanitizeFasta(textarea.value);
          textarea.dispatchEvent(new Event('input', { bubbles: true }));
          textarea.dispatchEvent(new Event('change', { bubbles: true }));
          render(textarea.value);
          var okPill = document.createElement('span');
          okPill.className = 'ngp-pf-chip ngp-pf-chip-ok';
          okPill.innerHTML = '<i class="bi bi-check-lg"></i> Sanitized';
          var chipsBox = bar.querySelector('.ngp-preflight-chips');
          if (chipsBox) chipsBox.appendChild(okPill);
        });
      }
    }

    var debounceTimer = null;
    function scheduleTextareaCheck() {
      lastSource = 'textarea';
      clearTimeout(debounceTimer);
      debounceTimer = setTimeout(function () {
        render(textarea.value);
      }, 120);
    }

    textarea.addEventListener('input', scheduleTextareaCheck);
    textarea.addEventListener('change', scheduleTextareaCheck);
    if (textarea.value && textarea.value.trim()) {
      render(textarea.value);
    }

    // Optional file input preflight via FileReader (reads up to 2 MB preview)
    if (opts.fileInput) {
      opts.fileInput.addEventListener('change', function () {
        var f = opts.fileInput.files && opts.fileInput.files[0];
        if (!f) {
          scheduleTextareaCheck();
          return;
        }
        lastSource = 'file';
        if (f.size > 5 * 1024 * 1024) {
          bar.classList.add('is-visible');
          bar.innerHTML =
            '<div class="ngp-preflight-chips">' +
            '<span class="ngp-pf-chip"><i class="bi bi-file-earmark-text"></i> ' + escapeHtml(f.name) + '</span>' +
            '<span class="ngp-pf-chip">' + (f.size / (1024 * 1024)).toFixed(1) + ' MB</span>' +
            '</div>';
          return;
        }
        var reader = new FileReader();
        reader.onload = function (ev) {
          render(String(ev.target.result || ''), f.name);
        };
        reader.readAsText(f);
      });
    }

    return { refresh: function () { lastSource = 'textarea'; render(textarea.value); } };
  }

  function attachFetcher(textarea, opts) {
    opts = opts || {};
    if (!textarea || textarea.dataset.ngpFetcherBound) return;
    textarea.dataset.ngpFetcherBound = '1';

    var single = !!opts.singleSequence;
    var accessionUrl = opts.accessionUrl || '/data/fetch/accession';
    var odbSearchUrl = opts.orthodbSearchUrl || '/data/fetch/orthodb/search';
    var odbFastaUrl = opts.orthodbFastaUrl || '/data/fetch/orthodb/fasta';

    var wrap = document.createElement('div');
    wrap.className = 'ngp-fetcher-wrap';
    wrap.innerHTML =
      '<button type="button" class="btn btn-outline-primary btn-sm ngp-fetcher-toggle" aria-expanded="false">' +
      '<i class="bi bi-cloud-download me-1"></i> ' +
      (single ? 'Fetch by NCBI / UniProt accession' : 'Fetch from NCBI / UniProt / OrthoDB') +
      '</button>' +
      '<div class="ngp-fetcher-panel" style="display:none;">' +
        '<div class="ngp-fetcher-tabs">' +
          '<button type="button" class="ngp-fetcher-tab is-active" data-tab="acc"><i class="bi bi-upc-scan me-1"></i>By Accession</button>' +
          (single ? '' : '<button type="button" class="ngp-fetcher-tab" data-tab="odb"><i class="bi bi-diagram-3 me-1"></i>Orthologs (OrthoDB)</button>') +
        '</div>' +
        '<div class="ngp-fetcher-body" data-pane="acc">' +
          '<div class="row g-2 align-items-center">' +
            '<div class="col">' +
              '<input type="text" class="form-control form-control-sm" data-role="acc-input" ' +
              'placeholder="' + (single ? 'e.g. P12345 or NM_000546' : 'e.g. Q9C035, NP_149023, P04637 (comma or space separated)') + '">' +
            '</div>' +
            (single ? '' :
              '<div class="col-auto">' +
                '<div class="form-check form-check-inline mb-0 small">' +
                  '<input class="form-check-input" type="checkbox" data-role="acc-append" id="ngp-acc-append-' + Math.random().toString(36).slice(2, 7) + '">' +
                  '<label class="form-check-label text-muted">Append</label>' +
                '</div>' +
              '</div>') +
            '<div class="col-auto">' +
              '<button type="button" class="btn btn-primary btn-sm" data-role="acc-go">' +
                '<i class="bi bi-download me-1"></i>Fetch' +
              '</button>' +
            '</div>' +
          '</div>' +
          '<div class="ngp-fetcher-status text-muted" data-role="acc-status">Fetches FASTA sequences directly from UniProt and NCBI.</div>' +
        '</div>' +
        (single ? '' :
        '<div class="ngp-fetcher-body" data-pane="odb" style="display:none;">' +
          '<div class="row g-2 align-items-center">' +
            '<div class="col-sm-5">' +
              '<input type="text" class="form-control form-control-sm" data-role="odb-query" placeholder="Gene / protein (e.g. TRIM5)">' +
            '</div>' +
            '<div class="col-sm-4">' +
              '<input type="text" class="form-control form-control-sm" data-role="odb-level" placeholder="Taxonomy level (e.g. Primates)">' +
            '</div>' +
            '<div class="col-sm-3 d-grid">' +
              '<button type="button" class="btn btn-primary btn-sm" data-role="odb-search">' +
                '<i class="bi bi-search me-1"></i>Search' +
              '</button>' +
            '</div>' +
          '</div>' +
          '<div class="d-flex flex-wrap align-items-center gap-3 mt-2 small text-muted">' +
            '<label class="d-inline-flex align-items-center gap-1 mb-0">' +
              '<input type="checkbox" class="form-check-input mt-0" data-role="odb-one-per-sp" checked> 1 sequence per species' +
            '</label>' +
            '<label class="d-inline-flex align-items-center gap-1 mb-0">' +
              'Max sequences: ' +
              '<select class="form-select form-select-sm d-inline-block w-auto py-0" data-role="odb-max">' +
                '<option value="30">30</option>' +
                '<option value="60" selected>60</option>' +
                '<option value="100">100</option>' +
              '</select>' +
            '</label>' +
          '</div>' +
          '<div class="ngp-fetcher-status text-muted" data-role="odb-status">Search OrthoDB orthologous groups and load orthologs directly into the form.</div>' +
          '<div class="ngp-odb-results" data-role="odb-results" style="display:none;"></div>' +
        '</div>') +
      '</div>';

    // Insert right after the preflight bar (if present) or directly after the textarea
    var anchor = (textarea.nextElementSibling && textarea.nextElementSibling.classList.contains('ngp-preflight-bar'))
      ? textarea.nextElementSibling : textarea;
    anchor.insertAdjacentElement('afterend', wrap);

    // Fix checkbox label association
    var appendCb = wrap.querySelector('[data-role="acc-append"]');
    if (appendCb && appendCb.nextElementSibling) {
      appendCb.nextElementSibling.setAttribute('for', appendCb.id);
    }

    var toggleBtn = wrap.querySelector('.ngp-fetcher-toggle');
    var panel = wrap.querySelector('.ngp-fetcher-panel');
    toggleBtn.addEventListener('click', function () {
      var open = panel.style.display === 'none';
      panel.style.display = open ? 'block' : 'none';
      toggleBtn.setAttribute('aria-expanded', open ? 'true' : 'false');
    });

    // Tab switching
    var tabs = wrap.querySelectorAll('.ngp-fetcher-tab');
    var panes = wrap.querySelectorAll('.ngp-fetcher-body');
    tabs.forEach(function (tab) {
      tab.addEventListener('click', function () {
        var target = tab.getAttribute('data-tab');
        tabs.forEach(function (t) { t.classList.toggle('is-active', t === tab); });
        panes.forEach(function (p) {
          p.style.display = p.getAttribute('data-pane') === target ? 'block' : 'none';
        });
      });
    });

    function writeToTextarea(fastaText, append) {
      if (append && textarea.value.trim()) {
        textarea.value = textarea.value.replace(/\s+$/, '') + '\n' + fastaText;
      } else {
        textarea.value = fastaText;
      }
      textarea.dispatchEvent(new Event('input', { bubbles: true }));
      textarea.dispatchEvent(new Event('change', { bubbles: true }));
    }

    // Accession fetch
    var accInput = wrap.querySelector('[data-role="acc-input"]');
    var accBtn = wrap.querySelector('[data-role="acc-go"]');
    var accStatus = wrap.querySelector('[data-role="acc-status"]');

    function runAccFetch() {
      var q = (accInput.value || '').trim();
      if (!q) {
        accStatus.className = 'ngp-fetcher-status text-danger';
        accStatus.textContent = 'Please enter at least one accession number.';
        return;
      }
      accBtn.disabled = true;
      accStatus.className = 'ngp-fetcher-status text-muted';
      accStatus.innerHTML = '<i class="bi bi-arrow-clockwise spin me-1"></i> Fetching from UniProt / NCBI...';
      var url = accessionUrl + '?q=' + encodeURIComponent(q) + (single ? '&max=1' : '');
      fetch(url, { credentials: 'same-origin' })
        .then(function (r) { return r.json(); })
        .then(function (data) {
          if (data.fasta) {
            writeToTextarea(data.fasta, appendCb && appendCb.checked);
            var msg = 'Loaded ' + (data.fetched || []).length + ' sequence' + ((data.fetched || []).length === 1 ? '' : 's') + '.';
            if (data.not_found && data.not_found.length) {
              msg += ' Not found: ' + data.not_found.join(', ');
              accStatus.className = 'ngp-fetcher-status text-warning';
            } else {
              accStatus.className = 'ngp-fetcher-status text-success';
            }
            accStatus.textContent = msg;
          } else {
            accStatus.className = 'ngp-fetcher-status text-danger';
            accStatus.textContent = data.error || ('No sequences found for: ' + (data.not_found || [q]).join(', '));
          }
        })
        .catch(function () {
          accStatus.className = 'ngp-fetcher-status text-danger';
          accStatus.textContent = 'Network error while fetching accession(s).';
        })
        .finally(function () { accBtn.disabled = false; });
    }

    accBtn.addEventListener('click', runAccFetch);
    accInput.addEventListener('keydown', function (e) {
      if (e.key === 'Enter') { e.preventDefault(); runAccFetch(); }
    });

    // OrthoDB search + load
    var odbQuery = wrap.querySelector('[data-role="odb-query"]');
    var odbLevel = wrap.querySelector('[data-role="odb-level"]');
    var odbSearchBtn = wrap.querySelector('[data-role="odb-search"]');
    var odbStatus = wrap.querySelector('[data-role="odb-status"]');
    var odbResults = wrap.querySelector('[data-role="odb-results"]');
    var odbOnePerSp = wrap.querySelector('[data-role="odb-one-per-sp"]');
    var odbMax = wrap.querySelector('[data-role="odb-max"]');

    if (odbSearchBtn) {
      function runOdbSearch() {
        var q = (odbQuery.value || '').trim();
        var lv = (odbLevel.value || '').trim();
        if (!q) {
          odbStatus.className = 'ngp-fetcher-status text-danger';
          odbStatus.textContent = 'Please enter a gene or protein name (e.g. TRIM5).';
          return;
        }
        odbSearchBtn.disabled = true;
        odbResults.style.display = 'none';
        odbStatus.className = 'ngp-fetcher-status text-muted';
        odbStatus.innerHTML = '<i class="bi bi-arrow-clockwise spin me-1"></i> Searching OrthoDB...';

        var url = odbSearchUrl + '?query=' + encodeURIComponent(q) + '&level=' + encodeURIComponent(lv);
        fetch(url, { credentials: 'same-origin' })
          .then(function (r) { return r.json(); })
          .then(function (data) {
            if (data.error) {
              odbStatus.className = 'ngp-fetcher-status text-danger';
              odbStatus.textContent = data.error;
              return;
            }
            var groups = data.groups || [];
            if (!groups.length) {
              odbStatus.className = 'ngp-fetcher-status text-warning';
              odbStatus.textContent = 'No matching OrthoDB groups found.';
              return;
            }
            odbStatus.className = 'ngp-fetcher-status text-muted';
            odbStatus.textContent = 'Found ' + groups.length + ' group' + (groups.length === 1 ? '' : 's') +
              (data.resolved_level ? ' at level ' + data.resolved_level : '') + '. Pick one to load its orthologs:';

            odbResults.innerHTML = groups.map(function (g) {
              var metaParts = [g.id];
              if (g.level_name) metaParts.push(g.level_name);
              if (g.species_count) metaParts.push(g.species_count + ' species');
              if (g.gene_count) metaParts.push(g.gene_count + ' genes');
              return (
                '<div class="ngp-odb-row">' +
                  '<div>' +
                    '<div class="ngp-odb-title">' + escapeHtml(g.name) + '</div>' +
                    '<div class="ngp-odb-meta">' + escapeHtml(metaParts.join(' · ')) + '</div>' +
                  '</div>' +
                  '<button type="button" class="btn btn-outline-primary btn-sm flex-shrink-0" data-odb-load="' + escapeHtml(g.id) + '">' +
                    '<i class="bi bi-download me-1"></i>Load' +
                  '</button>' +
                '</div>'
              );
            }).join('');
            odbResults.style.display = 'block';

            odbResults.querySelectorAll('[data-odb-load]').forEach(function (btn) {
              btn.addEventListener('click', function () {
                var gid = btn.getAttribute('data-odb-load');
                btn.disabled = true;
                odbStatus.className = 'ngp-fetcher-status text-muted';
                odbStatus.innerHTML = '<i class="bi bi-arrow-clockwise spin me-1"></i> Fetching orthologs for ' + escapeHtml(gid) + '...';
                var fUrl = odbFastaUrl + '?id=' + encodeURIComponent(gid) +
                  '&one_per_species=' + (odbOnePerSp && odbOnePerSp.checked ? '1' : '0') +
                  '&max_seqs=' + encodeURIComponent(odbMax ? odbMax.value : '60');
                fetch(fUrl, { credentials: 'same-origin' })
                  .then(function (r) { return r.json(); })
                  .then(function (res) {
                    if (res.fasta) {
                      writeToTextarea(res.fasta, false);
                      odbStatus.className = 'ngp-fetcher-status text-success';
                      odbStatus.textContent = 'Loaded ' + res.count + ' ortholog' + (res.count === 1 ? '' : 's') +
                        (res.truncated ? ' (capped from ' + res.total_in_group + ' in group)' : '') + ' from ' + gid + '.';
                    } else {
                      odbStatus.className = 'ngp-fetcher-status text-danger';
                      odbStatus.textContent = res.error || 'No FASTA sequences returned for this group.';
                    }
                  })
                  .catch(function () {
                    odbStatus.className = 'ngp-fetcher-status text-danger';
                    odbStatus.textContent = 'Network error while downloading FASTA from OrthoDB.';
                  })
                  .finally(function () { btn.disabled = false; });
              });
            });
          })
          .catch(function () {
            odbStatus.className = 'ngp-fetcher-status text-danger';
            odbStatus.textContent = 'Network error while searching OrthoDB.';
          })
          .finally(function () { odbSearchBtn.disabled = false; });
      }

      odbSearchBtn.addEventListener('click', runOdbSearch);
      odbQuery.addEventListener('keydown', function (e) {
        if (e.key === 'Enter') { e.preventDefault(); runOdbSearch(); }
      });
      odbLevel.addEventListener('keydown', function (e) {
        if (e.key === 'Enter') { e.preventDefault(); runOdbSearch(); }
      });
    }
  }

  // Auto-attach on standard UploadForm (id_pasted_text) when DOM is ready
  function autoInit() {
    var pasted = document.getElementById('id_pasted_text');
    if (pasted) {
      var fileInput = document.getElementById('id_input_file');
      attachPreflight(pasted, { fileInput: fileInput, singleSequence: false });
      attachFetcher(pasted, { singleSequence: false });
    }
  }

  if (document.readyState === 'loading') {
    document.addEventListener('DOMContentLoaded', autoInit);
  } else {
    autoInit();
  }

  window.NGPSequenceTools = {
    analyzeFasta: analyzeFasta,
    sanitizeFasta: sanitizeFasta,
    sanitizeId: sanitizeId,
    attachPreflight: attachPreflight,
    attachFetcher: attachFetcher
  };
})(window);
