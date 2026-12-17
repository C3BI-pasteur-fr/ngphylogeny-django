/* Modern high-DPI Canvas Multiple Sequence Alignment Viewer for NGPhylogeny.fr */
(function (window, document) {
  'use strict';

  var NT_COLORS = {
    A: '#4caf50', T: '#e05a47', U: '#e05a47', C: '#3b82c4', G: '#e09a36',
    N: '#cbd5e1', '-': '#ffffff', '.': '#ffffff'
  };

  var CLUSTAL_COLORS = {
    A: '#80a0f0', I: '#80a0f0', L: '#80a0f0', M: '#80a0f0', F: '#80a0f0', W: '#80a0f0', V: '#80a0f0',
    K: '#f04040', R: '#f04040',
    E: '#c048c0', D: '#c048c0',
    N: '#30b850', Q: '#30b850', S: '#30b850', T: '#30b850',
    C: '#f08080',
    G: '#f09048',
    P: '#d8c830',
    H: '#2aa8a8', Y: '#2aa8a8',
    X: '#cbd5e1', '-': '#ffffff', '.': '#ffffff'
  };

  // Taylor (1997) amino acid color scheme (W.R. Taylor, Protein Eng. 10:743-746;
  // matches Jalview and the previous BioJS MSAViewer palette)
  var TAYLOR_COLORS = {
    A: '#ccff00', R: '#0000ff', N: '#cc00ff', D: '#ff0000', C: '#ffff00',
    Q: '#ff00cc', E: '#ff0066', G: '#ff9900', H: '#0066ff', I: '#66ff00',
    L: '#33ff00', K: '#6600ff', M: '#00ff00', F: '#00ff66', P: '#ffcc00',
    S: '#ff3300', T: '#ff6600', W: '#00ccff', Y: '#00ffcc', V: '#99ff00',
    B: '#ffffff', X: '#ffffff', Z: '#ffffff', '-': '#ffffff', '.': '#ffffff'
  };

  var DARK_BG_COLORS = {
    '#4caf50': true, '#e05a47': true, '#3b82c4': true,
    '#f04040': true, '#c048c0': true,
    '#0000ff': true, '#6600ff': true, '#0066ff': true, '#cc00ff': true,
    '#ff0000': true, '#ff0066': true, '#ff3300': true, '#ff00cc': true
  };

  var PROTEIN_SCHEMES = { clustal: true, taylor: true, hydro: true, identity: true };
  var PROTEIN_SCHEME_STORAGE_KEY = 'ngp_msa_protein_scheme';

  function loadSavedProteinScheme() {
    try {
      var saved = window.localStorage && window.localStorage.getItem(PROTEIN_SCHEME_STORAGE_KEY);
      if (saved && PROTEIN_SCHEMES[saved]) return saved;
    } catch (e) {}
    return 'clustal';
  }

  function saveProteinScheme(scheme) {
    if (!PROTEIN_SCHEMES[scheme]) return;
    try {
      if (window.localStorage) window.localStorage.setItem(PROTEIN_SCHEME_STORAGE_KEY, scheme);
    } catch (e) {}
  }

  // Kyte-Doolittle hydropathy (-4.5 hydrophilic blue -> +4.5 hydrophobic red/amber)
  var HYDRO_VALS = {
    I: 4.5, V: 4.2, L: 3.8, F: 2.8, C: 2.5, M: 1.9, A: 1.8, G: -0.4, T: -0.7,
    S: -0.8, W: -0.9, Y: -1.3, P: -1.6, H: -3.2, E: -3.5, Q: -3.5, D: -3.5,
    N: -3.5, K: -3.9, R: -4.5
  };

  function hydroColor(ch) {
    if (!(ch in HYDRO_VALS)) return '#f1f5f9';
    var t = (HYDRO_VALS[ch] + 4.5) / 9.0; // 0..1
    var r = Math.round(60 + t * 180);
    var g = Math.round(130 + (1 - Math.abs(t - 0.5) * 2) * 70);
    var b = Math.round(215 - t * 155);
    return 'rgb(' + r + ',' + g + ',' + b + ')';
  }

  function parseFasta(text) {
    var seqs = [];
    var lines = String(text || '').split(/\r?\n/);
    var cur = null;
    for (var i = 0; i < lines.length; i++) {
      var line = lines[i];
      if (line.startsWith('>')) {
        if (cur) seqs.push(cur);
        cur = { name: line.slice(1).trim().split(/\s+/)[0] || ('seq_' + (seqs.length + 1)), desc: line.slice(1).trim(), seq: '' };
      } else if (cur) {
        cur.seq += line.replace(/\s+/g, '').toUpperCase();
      }
    }
    if (cur) seqs.push(cur);
    var maxLen = 0;
    for (var j = 0; j < seqs.length; j++) {
      if (seqs[j].seq.length > maxLen) maxLen = seqs[j].seq.length;
    }
    // Pad shorter rows with '-' for uniform grid
    for (var k = 0; k < seqs.length; k++) {
      if (seqs[k].seq.length < maxLen) {
        seqs[k].seq += '-'.repeat(maxLen - seqs[k].seq.length);
      }
    }
    return { seqs: seqs, length: maxLen };
  }

  function detectAlphabet(seqs) {
    var sample = '';
    for (var i = 0; i < seqs.length && sample.length < 15000; i++) {
      sample += seqs[i].seq.slice(0, 1000);
    }
    var clean = sample.replace(/[\-.\s?*]/g, '');
    if (!clean) return 'Unknown';
    if (/^[ACGTURYSWKMBDHVN]+$/.test(clean)) {
      return clean.indexOf('U') !== -1 && clean.indexOf('T') === -1 ? 'RNA' : 'DNA';
    }
    return 'Protein';
  }

  function computeColumns(seqs, length) {
    var consensus = new Array(length);
    var conservation = new Float32Array(length);
    var gapFrac = new Float32Array(length);
    var n = seqs.length || 1;
    for (var col = 0; col < length; col++) {
      var counts = {};
      var bestChar = '-';
      var bestCount = 0;
      var gaps = 0;
      for (var row = 0; row < seqs.length; row++) {
        var ch = seqs[row].seq.charAt(col) || '-';
        if (ch === '-' || ch === '.') {
          gaps++;
          continue;
        }
        var c = (counts[ch] || 0) + 1;
        counts[ch] = c;
        if (c > bestCount) {
          bestCount = c;
          bestChar = ch;
        }
      }
      consensus[col] = bestChar;
      conservation[col] = bestCount / n;
      gapFrac[col] = gaps / n;
    }
    return { consensus: consensus, conservation: conservation, gapFrac: gapFrac };
  }

  function NGPMSAViewer(rootEl, fastaText, opts) {
    this.root = rootEl;
    this.rawFasta = fastaText || '';
    this.opts = opts || {};

    var parsed = parseFasta(this.rawFasta);
    this.originalSeqs = parsed.seqs.slice();
    this.seqs = parsed.seqs;
    this.length = parsed.length;
    this.alphabet = detectAlphabet(this.seqs);
    var colStats = computeColumns(this.seqs, this.length);
    this.consensus = colStats.consensus;
    this.conservation = colStats.conservation;
    this.gapFrac = colStats.gapFrac;

    this.colWidth = this.opts.colWidth || 15;
    this.rowHeight = this.opts.rowHeight || 20;
    this.scheme = this.opts.scheme || (
      this.alphabet === 'DNA' || this.alphabet === 'RNA'
        ? 'nucleotide'
        : loadSavedProteinScheme()
    );
    this.diffMode = false;
    this.searchQuery = '';
    this.matchedRows = {};
    this.highlightedName = null;
    this.tipColors = {};
    this.isTreeOrdered = false;

    this._buildDom();
    this._bindEvents();
    this.render();
  }

  NGPMSAViewer.prototype._colorFor = function (ch, col) {
    if (ch === '-' || ch === '.') return '#ffffff';
    if (this.diffMode && ch === this.consensus[col]) return '#f8fafc';
    if (this.scheme === 'nucleotide') return NT_COLORS[ch] || '#e2e8f0';
    if (this.scheme === 'clustal') return CLUSTAL_COLORS[ch] || '#e2e8f0';
    if (this.scheme === 'taylor') return TAYLOR_COLORS[ch] || '#e2e8f0';
    if (this.scheme === 'hydro') return hydroColor(ch);
    if (this.scheme === 'identity') {
      if (ch !== this.consensus[col]) return '#f8fafc';
      var c = this.conservation[col];
      if (c >= 0.9) return '#3b6998';
      if (c >= 0.7) return '#6b96c2';
      if (c >= 0.5) return '#a8c3df';
      return '#dbe8f5';
    }
    return '#e2e8f0';
  };

  NGPMSAViewer.prototype._textColorFor = function (bg, ch, col) {
    if (ch === '-' || ch === '.') return '#94a3b8';
    if (this.diffMode && ch === this.consensus[col]) return '#cbd5e1';
    if (this.scheme === 'identity' && ch === this.consensus[col] && this.conservation[col] >= 0.7) return '#ffffff';
    if (DARK_BG_COLORS[bg]) return '#ffffff';
    return '#1e293b';
  };

  NGPMSAViewer.prototype._buildDom = function () {
    var self = this;
    var meanCons = 0;
    for (var i = 0; i < this.length; i++) meanCons += this.conservation[i];
    var avgConsPct = this.length ? Math.round((meanCons / this.length) * 100) : 0;

    this.root.innerHTML =
      '<div class="msa-viewer-card">' +
        '<div class="msa-toolbar">' +
          '<div class="msa-tb-group">' +
            '<label class="small text-muted mb-0 fw-semibold">Colors:</label>' +
            '<select class="form-select form-select-sm" data-msa="scheme" style="width:auto;">' +
              '<option value="clustal"' + (this.scheme === 'clustal' ? ' selected' : '') + '>ClustalX (Protein)</option>' +
              '<option value="taylor"' + (this.scheme === 'taylor' ? ' selected' : '') + '>Taylor (Protein)</option>' +
              '<option value="nucleotide"' + (this.scheme === 'nucleotide' ? ' selected' : '') + '>Nucleotide</option>' +
              '<option value="hydro"' + (this.scheme === 'hydro' ? ' selected' : '') + '>Hydrophobicity</option>' +
              '<option value="identity"' + (this.scheme === 'identity' ? ' selected' : '') + '>Consensus identity</option>' +
            '</select>' +
            '<button type="button" class="btn btn-outline-secondary btn-sm" data-msa="diff" aria-pressed="false" title="Show dots where residues match consensus">Diff mode</button>' +
          '</div>' +
          '<span class="msa-tb-sep"></span>' +
          '<div class="msa-tb-group">' +
            '<div class="btn-group" role="group">' +
              '<button type="button" class="btn btn-outline-secondary btn-sm" data-msa="zoom-out" title="Zoom out"><i class="bi bi-zoom-out"></i></button>' +
              '<button type="button" class="btn btn-outline-secondary btn-sm" data-msa="zoom-in" title="Zoom in"><i class="bi bi-zoom-in"></i></button>' +
            '</div>' +
            '<input type="range" min="4" max="24" value="' + this.colWidth + '" data-msa="col-width" style="width:74px;accent-color:#3b6998;" title="Column width">' +
          '</div>' +
          '<span class="msa-tb-sep"></span>' +
          '<div class="msa-tb-group">' +
            '<div class="input-group input-group-sm" style="width:170px;">' +
              '<span class="input-group-text bg-white"><i class="bi bi-search"></i></span>' +
              '<input type="search" class="form-control form-control-sm" data-msa="search" placeholder="Find sequence...">' +
            '</div>' +
          '</div>' +
          '<span class="msa-tb-sep"></span>' +
          '<div class="msa-tb-group ms-auto">' +
            '<button type="button" class="btn btn-outline-secondary btn-sm" data-msa="fullscreen" title="Toggle fullscreen"><i class="bi bi-arrows-fullscreen"></i></button>' +
            '<button type="button" class="btn btn-outline-secondary btn-sm" data-msa="export-png" title="Export visible alignment view as PNG"><i class="bi bi-image me-1"></i>PNG</button>' +
            '<button type="button" class="btn btn-outline-secondary btn-sm" data-msa="export-fasta" title="Download alignment FASTA"><i class="bi bi-download me-1"></i>FASTA</button>' +
          '</div>' +
        '</div>' +
        '<div class="msa-summary-pills">' +
          '<span class="msa-pill">' + this.seqs.length + ' sequences</span>' +
          '<span class="msa-pill">' + this.length + ' columns</span>' +
          '<span class="msa-pill">' + this.alphabet + '</span>' +
          '<span class="msa-pill">Mean conservation ' + avgConsPct + '%</span>' +
          '<span class="msa-hover-readout" data-msa="hover">Hover any residue to inspect</span>' +
        '</div>' +
        '<div class="msa-viewport-grid">' +
          '<div class="msa-corner">' +
            '<span>Position</span>' +
            '<span>Conservation</span>' +
            '<span>Consensus</span>' +
          '</div>' +
          '<div class="msa-header-wrap"><canvas data-msa="header-canvas"></canvas></div>' +
          '<div class="msa-labels-wrap"><canvas data-msa="labels-canvas"></canvas></div>' +
          '<div class="msa-canvas-scroll" data-msa="scroll">' +
            '<div class="msa-scroll-spacer" data-msa="spacer">' +
              '<canvas class="msa-sticky-canvas" data-msa="main-canvas"></canvas>' +
            '</div>' +
          '</div>' +
        '</div>' +
        '<div class="msa-minimap-bar">' +
          '<span class="msa-minimap-label">Overview</span>' +
          '<canvas class="msa-minimap-canvas" data-msa="minimap"></canvas>' +
        '</div>' +
      '</div>';

    this.card = this.root.querySelector('.msa-viewer-card');
    this.scrollEl = this.root.querySelector('[data-msa="scroll"]');
    this.spacerEl = this.root.querySelector('[data-msa="spacer"]');
    this.mainCanvas = this.root.querySelector('[data-msa="main-canvas"]');
    this.headerCanvas = this.root.querySelector('[data-msa="header-canvas"]');
    this.labelsCanvas = this.root.querySelector('[data-msa="labels-canvas"]');
    this.minimapCanvas = this.root.querySelector('[data-msa="minimap"]');
    this.hoverEl = this.root.querySelector('[data-msa="hover"]');
    this.headerWrap = this.root.querySelector('.msa-header-wrap');
    this.labelsWrap = this.root.querySelector('.msa-labels-wrap');

    this._renderPending = false;
    this._scheduleRender = function () {
      if (self._renderPending) return;
      self._renderPending = true;
      window.requestAnimationFrame(function () {
        self._renderPending = false;
        self.render();
      });
    };
  };

  NGPMSAViewer.prototype._bindEvents = function () {
    var self = this;
    this.scrollEl.addEventListener('scroll', this._scheduleRender);
    window.addEventListener('resize', this._scheduleRender);

    // Wheel over labels scrolls alignment vertically
    this.labelsWrap.addEventListener('wheel', function (e) {
      self.scrollEl.scrollTop += e.deltaY;
      e.preventDefault();
    }, { passive: false });

    this.root.querySelector('[data-msa="scheme"]').addEventListener('change', function () {
      self.scheme = this.value;
      if (self.alphabet !== 'DNA' && self.alphabet !== 'RNA') {
        saveProteinScheme(self.scheme);
      }
      self.render();
    });

    var diffBtn = this.root.querySelector('[data-msa="diff"]');
    diffBtn.addEventListener('click', function () {
      self.diffMode = !self.diffMode;
      diffBtn.classList.toggle('active', self.diffMode);
      diffBtn.setAttribute('aria-pressed', self.diffMode ? 'true' : 'false');
      self.render();
    });

    var colSlider = this.root.querySelector('[data-msa="col-width"]');
    function setColWidth(w) {
      self.colWidth = Math.max(4, Math.min(24, w));
      self.rowHeight = self.colWidth < 8 ? 14 : 20;
      colSlider.value = self.colWidth;
      self.render();
    }
    colSlider.addEventListener('input', function () { setColWidth(parseInt(this.value, 10)); });
    this.root.querySelector('[data-msa="zoom-in"]').addEventListener('click', function () { setColWidth(self.colWidth + 3); });
    this.root.querySelector('[data-msa="zoom-out"]').addEventListener('click', function () { setColWidth(self.colWidth - 3); });

    this.root.querySelector('[data-msa="search"]').addEventListener('input', function () {
      var q = (this.value || '').trim().toLowerCase();
      self.searchQuery = q;
      self.matchedRows = {};
      var firstMatch = -1;
      if (q) {
        for (var i = 0; i < self.seqs.length; i++) {
          if (self.seqs[i].name.toLowerCase().indexOf(q) !== -1) {
            self.matchedRows[i] = true;
            if (firstMatch === -1) firstMatch = i;
          }
        }
        if (firstMatch !== -1) {
          self.scrollEl.scrollTop = Math.max(0, firstMatch * self.rowHeight - 40);
        }
      }
      self.render();
    });

    // Hover inspector + optional linked-tree hover callback
    var lastHoverSeq = null;
    function notifyHover(name) {
      if (name === lastHoverSeq) return;
      lastHoverSeq = name;
      if (typeof self.opts.onSequenceHover === 'function') {
        self.opts.onSequenceHover(name);
      }
    }
    this.mainCanvas.addEventListener('mousemove', function (e) {
      var rect = self.mainCanvas.getBoundingClientRect();
      var x = e.clientX - rect.left + self.scrollEl.scrollLeft;
      var y = e.clientY - rect.top + self.scrollEl.scrollTop;
      var col = Math.floor(x / self.colWidth);
      var row = Math.floor(y / self.rowHeight);
      if (row >= 0 && row < self.seqs.length && col >= 0 && col < self.length) {
        var s = self.seqs[row];
        var ch = s.seq.charAt(col);
        var consPct = Math.round(self.conservation[col] * 100);
        var gapPct = Math.round(self.gapFrac[col] * 100);
        self.hoverEl.textContent = s.name + '  |  col ' + (col + 1) + '  |  ' + ch + '  |  cons ' + consPct + '%  |  gaps ' + gapPct + '%';
        notifyHover(s.name);
      } else {
        notifyHover(null);
      }
    });
    this.mainCanvas.addEventListener('mouseleave', function () { notifyHover(null); });
    this.labelsCanvas.addEventListener('mousemove', function (e) {
      var rect = self.labelsCanvas.getBoundingClientRect();
      var y = e.clientY - rect.top + self.scrollEl.scrollTop;
      var row = Math.floor(y / self.rowHeight);
      if (row >= 0 && row < self.seqs.length) {
        notifyHover(self.seqs[row].name);
      } else {
        notifyHover(null);
      }
    });
    this.labelsCanvas.addEventListener('mouseleave', function () { notifyHover(null); });
    this.labelsCanvas.addEventListener('click', function (e) {
      var rect = self.labelsCanvas.getBoundingClientRect();
      var y = e.clientY - rect.top + self.scrollEl.scrollTop;
      var row = Math.floor(y / self.rowHeight);
      if (row >= 0 && row < self.seqs.length && typeof self.opts.onSequenceClick === 'function') {
        self.opts.onSequenceClick(self.seqs[row].name);
      }
    });

    // Minimap click & drag jump
    function jumpFromMinimap(clientX) {
      var rect = self.minimapCanvas.getBoundingClientRect();
      if (!rect.width) return;
      var frac = Math.max(0, Math.min(1, (clientX - rect.left) / rect.width));
      var totalW = self.length * self.colWidth;
      var viewW = self.scrollEl.clientWidth;
      self.scrollEl.scrollLeft = Math.max(0, frac * totalW - viewW / 2);
    }
    var draggingMap = false;
    this.minimapCanvas.addEventListener('mousedown', function (e) {
      draggingMap = true;
      jumpFromMinimap(e.clientX);
    });
    window.addEventListener('mousemove', function (e) {
      if (draggingMap) jumpFromMinimap(e.clientX);
    });
    window.addEventListener('mouseup', function () { draggingMap = false; });

    // Fullscreen
    var fsBtn = this.root.querySelector('[data-msa="fullscreen"]');
    fsBtn.addEventListener('click', function () {
      var active = !self.card.classList.contains('msa-fullscreen');
      self.card.classList.toggle('msa-fullscreen', active);
      fsBtn.classList.toggle('active', active);
      self.render();
    });
    document.addEventListener('keydown', function (e) {
      if (e.key === 'Escape' && self.card.classList.contains('msa-fullscreen')) {
        self.card.classList.remove('msa-fullscreen');
        fsBtn.classList.remove('active');
        self.render();
      }
    });

    // Export FASTA & PNG
    this.root.querySelector('[data-msa="export-fasta"]').addEventListener('click', function () {
      var blob = new Blob([self.rawFasta], { type: 'text/plain;charset=utf-8' });
      var url = URL.createObjectURL(blob);
      var a = document.createElement('a');
      a.href = url;
      a.download = 'alignment.fasta';
      document.body.appendChild(a);
      a.click();
      a.remove();
      setTimeout(function () { URL.revokeObjectURL(url); }, 1000);
    });

    this.root.querySelector('[data-msa="export-png"]').addEventListener('click', function () {
      var dpr = window.devicePixelRatio || 1;
      var lw = self.labelsWrap.clientWidth || 195;
      var hh = self.headerWrap.clientHeight || 74;
      var mw = self.scrollEl.clientWidth || 600;
      var mh = self.scrollEl.clientHeight || 400;
      var out = document.createElement('canvas');
      out.width = (lw + mw) * dpr;
      out.height = (hh + mh) * dpr;
      var ctx = out.getContext('2d');
      ctx.fillStyle = '#ffffff';
      ctx.fillRect(0, 0, out.width, out.height);
      ctx.drawImage(self.headerCanvas, lw * dpr, 0);
      ctx.drawImage(self.labelsCanvas, 0, hh * dpr);
      ctx.drawImage(self.mainCanvas, lw * dpr, hh * dpr);
      out.toBlob(function (blob) {
        if (!blob) return;
        var url = URL.createObjectURL(blob);
        var a = document.createElement('a');
        a.href = url;
        a.download = 'alignment.png';
        document.body.appendChild(a);
        a.click();
        a.remove();
        setTimeout(function () { URL.revokeObjectURL(url); }, 1000);
      }, 'image/png');
    });
  };

  NGPMSAViewer.prototype.render = function () {
    var dpr = window.devicePixelRatio || 1;
    var totalW = Math.max(1, this.length * this.colWidth);
    var totalH = Math.max(1, this.seqs.length * this.rowHeight);
    this.spacerEl.style.width = totalW + 'px';
    this.spacerEl.style.height = totalH + 'px';

    var viewW = Math.max(100, this.scrollEl.clientWidth);
    var viewH = Math.max(100, this.scrollEl.clientHeight);
    var scrollX = this.scrollEl.scrollLeft;
    var scrollY = this.scrollEl.scrollTop;

    var startCol = Math.max(0, Math.floor(scrollX / this.colWidth));
    var endCol = Math.min(this.length, Math.ceil((scrollX + viewW) / this.colWidth) + 1);
    var startRow = Math.max(0, Math.floor(scrollY / this.rowHeight));
    var endRow = Math.min(this.seqs.length, Math.ceil((scrollY + viewH) / this.rowHeight) + 1);

    // 1. Main alignment canvas
    this.mainCanvas.width = Math.round(viewW * dpr);
    this.mainCanvas.height = Math.round(viewH * dpr);
    this.mainCanvas.style.width = viewW + 'px';
    this.mainCanvas.style.height = viewH + 'px';
    var ctx = this.mainCanvas.getContext('2d');
    ctx.setTransform(dpr, 0, 0, dpr, 0, 0);
    ctx.fillStyle = '#ffffff';
    ctx.fillRect(0, 0, viewW, viewH);

    var showLetters = this.colWidth >= 10;
    if (showLetters) {
      ctx.font = '600 ' + Math.min(13, Math.max(9, this.colWidth - 3)) + 'px ui-monospace, SFMono-Regular, Menlo, Consolas, monospace';
      ctx.textAlign = 'center';
      ctx.textBaseline = 'middle';
    }

    for (var r = startRow; r < endRow; r++) {
      var y = r * this.rowHeight - scrollY;
      var seq = this.seqs[r].seq;
      var isMatch = !!this.matchedRows[r] || (this.highlightedName && this.seqs[r].name === this.highlightedName);
      for (var c = startCol; c < endCol; c++) {
        var x = c * this.colWidth - scrollX;
        var ch = seq.charAt(c);
        var bg = this._colorFor(ch, c);
        ctx.fillStyle = bg;
        ctx.fillRect(x, y, this.colWidth, this.rowHeight);
        if (showLetters) {
          var drawCh = (this.diffMode && ch !== '-' && ch !== '.' && ch === this.consensus[c]) ? '.' : ch;
          ctx.fillStyle = this._textColorFor(bg, ch, c);
          ctx.fillText(drawCh, x + this.colWidth / 2, y + this.rowHeight / 2 + 0.5);
        }
      }
      if (isMatch) {
        ctx.strokeStyle = '#d98a3c';
        ctx.lineWidth = 1.5;
        ctx.strokeRect(0.5, y + 0.5, viewW - 1, this.rowHeight - 1);
      }
    }

    // 2. Header canvas (ruler + conservation bar + consensus)
    var hdrH = this.headerWrap.clientHeight || 74;
    this.headerCanvas.width = Math.round(viewW * dpr);
    this.headerCanvas.height = Math.round(hdrH * dpr);
    this.headerCanvas.style.width = viewW + 'px';
    this.headerCanvas.style.height = hdrH + 'px';
    var hctx = this.headerCanvas.getContext('2d');
    hctx.setTransform(dpr, 0, 0, dpr, 0, 0);
    hctx.fillStyle = '#fafbfc';
    hctx.fillRect(0, 0, viewW, hdrH);

    // Ruler ticks every 10 columns (or 20/50 when zoomed out)
    var tickStep = this.colWidth >= 10 ? 10 : (this.colWidth >= 6 ? 20 : 50);
    hctx.font = '600 10px system-ui, -apple-system, sans-serif';
    hctx.fillStyle = '#64748b';
    hctx.strokeStyle = '#cbd5e1';
    hctx.textAlign = 'left';
    hctx.textBaseline = 'top';
    for (var col = startCol; col < endCol; col++) {
      var cx = col * this.colWidth - scrollX;
      var pos1 = col + 1;
      if (pos1 === 1 || pos1 % tickStep === 0) {
        hctx.fillText(String(pos1), cx + 2, 3);
        hctx.beginPath();
        hctx.moveTo(cx + 0.5, 14);
        hctx.lineTo(cx + 0.5, 20);
        hctx.stroke();
      }
      // Conservation bar (y = 22..50)
      var cons = this.conservation[col];
      var barH = Math.max(1, Math.round(cons * 26));
      hctx.fillStyle = cons >= 0.85 ? '#2a8f7a' : (cons >= 0.55 ? '#3b6998' : '#cbd5e1');
      hctx.fillRect(cx + 1, 50 - barH, Math.max(1, this.colWidth - 2), barH);

      // Consensus letter (y = 53..72)
      if (showLetters) {
        hctx.fillStyle = '#1b3a57';
        hctx.font = '700 11px ui-monospace, SFMono-Regular, Menlo, Consolas, monospace';
        hctx.textAlign = 'center';
        hctx.fillText(this.consensus[col], cx + this.colWidth / 2, 55);
        hctx.font = '600 10px system-ui, -apple-system, sans-serif';
        hctx.textAlign = 'left';
      }
    }

    // 3. Labels canvas (left sticky sequence IDs)
    var lblW = this.labelsWrap.clientWidth || 195;
    this.labelsCanvas.width = Math.round(lblW * dpr);
    this.labelsCanvas.height = Math.round(viewH * dpr);
    this.labelsCanvas.style.width = lblW + 'px';
    this.labelsCanvas.style.height = viewH + 'px';
    var lctx = this.labelsCanvas.getContext('2d');
    lctx.setTransform(dpr, 0, 0, dpr, 0, 0);
    lctx.fillStyle = '#fafbfc';
    lctx.fillRect(0, 0, lblW, viewH);
    lctx.font = '500 11.5px ui-monospace, SFMono-Regular, Menlo, Consolas, monospace';
    lctx.textBaseline = 'middle';

    for (var lr = startRow; lr < endRow; lr++) {
      var ly = lr * this.rowHeight - scrollY;
      var rawName = this.seqs[lr].name;
      var matched = !!this.matchedRows[lr] || (this.highlightedName && rawName === this.highlightedName);
      if (matched) {
        lctx.fillStyle = '#fef3c7';
        lctx.fillRect(0, ly, lblW, this.rowHeight);
      } else if (lr % 2 === 1) {
        lctx.fillStyle = '#f3f6fa';
        lctx.fillRect(0, ly, lblW, this.rowHeight);
      }
      var dotColor = this.tipColors && this.tipColors[rawName];
      var textX = 8;
      if (dotColor) {
        lctx.fillStyle = dotColor;
        lctx.beginPath();
        lctx.arc(11, ly + this.rowHeight / 2, 3.8, 0, Math.PI * 2);
        lctx.fill();
        textX = 20;
      }
      lctx.fillStyle = matched ? '#92400e' : '#1b3a57';
      var maxLen = dotColor ? 21 : 23;
      var name = rawName.length > maxLen ? rawName.slice(0, maxLen - 1) + '…' : rawName;
      lctx.fillText(name, textX, ly + this.rowHeight / 2 + 0.5);
    }

    // 4. Minimap canvas (full conservation sparkline + viewport indicator)
    var mapW = Math.max(100, this.minimapCanvas.clientWidth);
    var mapH = 26;
    this.minimapCanvas.width = Math.round(mapW * dpr);
    this.minimapCanvas.height = Math.round(mapH * dpr);
    var mctx = this.minimapCanvas.getContext('2d');
    mctx.setTransform(dpr, 0, 0, dpr, 0, 0);
    mctx.fillStyle = '#ffffff';
    mctx.fillRect(0, 0, mapW, mapH);

    if (this.length > 0) {
      var step = Math.max(1, Math.floor(this.length / mapW));
      for (var px = 0; px < mapW; px++) {
        var cIdx = Math.min(this.length - 1, Math.floor((px / mapW) * this.length));
        var cVal = this.conservation[cIdx];
        var mh = Math.max(2, Math.round(cVal * (mapH - 4)));
        mctx.fillStyle = cVal >= 0.8 ? '#2a8f7a' : (cVal >= 0.5 ? '#7ea3c9' : '#d5e0ec');
        mctx.fillRect(px, mapH - mh - 1, 1, mh);
      }
      var vpX = (scrollX / totalW) * mapW;
      var vpW = Math.max(10, Math.min(mapW, (viewW / totalW) * mapW));
      mctx.fillStyle = 'rgba(59, 105, 152, 0.18)';
      mctx.fillRect(vpX, 0, vpW, mapH);
      mctx.strokeStyle = '#3b6998';
      mctx.lineWidth = 1.5;
      mctx.strokeRect(vpX + 0.5, 0.5, vpW - 1, mapH - 1);
    }
  };

  NGPMSAViewer.prototype.setSequenceOrder = function (orderedNames) {
    if (!Array.isArray(orderedNames) || !orderedNames.length) {
      return 0;
    }
    var byExact = {};
    var byLower = {};
    for (var i = 0; i < this.originalSeqs.length; i++) {
      var s = this.originalSeqs[i];
      byExact[s.name] = s;
      byLower[s.name.toLowerCase()] = s;
    }
    var reordered = [];
    var used = {};
    var matchedCount = 0;
    for (var j = 0; j < orderedNames.length; j++) {
      var key = orderedNames[j];
      var found = byExact[key] || byLower[String(key || '').toLowerCase()];
      if (found && !used[found.name]) {
        reordered.push(found);
        used[found.name] = true;
        matchedCount++;
      }
    }
    for (var k = 0; k < this.originalSeqs.length; k++) {
      var orig = this.originalSeqs[k];
      if (!used[orig.name]) {
        reordered.push(orig);
      }
    }
    this.seqs = reordered;
    this.isTreeOrdered = matchedCount > 0;
    this._recomputeSearchMatches();
    this.render();
    return matchedCount;
  };

  NGPMSAViewer.prototype.resetSequenceOrder = function () {
    this.seqs = this.originalSeqs.slice();
    this.isTreeOrdered = false;
    this._recomputeSearchMatches();
    this.render();
  };

  NGPMSAViewer.prototype._recomputeSearchMatches = function () {
    this.matchedRows = {};
    if (!this.searchQuery) return;
    for (var i = 0; i < this.seqs.length; i++) {
      if (this.seqs[i].name.toLowerCase().indexOf(this.searchQuery) !== -1) {
        this.matchedRows[i] = true;
      }
    }
  };

  NGPMSAViewer.prototype.setHighlightedSequence = function (name, scrollToIt) {
    this.highlightedName = name || null;
    if (scrollToIt && this.highlightedName) {
      for (var i = 0; i < this.seqs.length; i++) {
        if (this.seqs[i].name === this.highlightedName || this.seqs[i].name.toLowerCase() === this.highlightedName.toLowerCase()) {
          this.highlightedName = this.seqs[i].name;
          var targetY = i * this.rowHeight;
          var curTop = this.scrollEl.scrollTop;
          var viewH = this.scrollEl.clientHeight || 400;
          if (targetY < curTop || targetY + this.rowHeight > curTop + viewH) {
            this.scrollEl.scrollTop = Math.max(0, targetY - viewH / 2 + this.rowHeight / 2);
          }
          break;
        }
      }
    }
    this.render();
  };

  NGPMSAViewer.prototype.setTipColors = function (colorMap) {
    this.tipColors = colorMap || {};
    this.render();
  };

  window.NGPMSAViewer = NGPMSAViewer;
})(window, document);
