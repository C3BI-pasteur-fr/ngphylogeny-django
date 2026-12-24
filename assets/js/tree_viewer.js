/* Shared NGPhylogeny phylogenetic tree viewer engine built on phylotree.js 2.6.0.
 *
 * Used by:
 *   - /data/displaytree/<id>   (templates/treeviz/tree.html)
 *   - /workspace/history/<id>  (templates/workspace/include/history_contents_provenance_ajax.html)
 *   - /blast/<id>              (templates/blast/result.html)
 *
 * Expects jQuery ($) and phylotree-2.6.0 (loaded via templates/include/tree_viewer_assets.html).
 */
(function (window, document, $) {
    'use strict';

    var cssCacheByUrl = {};

    /**
     * Strip leading minus signs on negative branch lengths (e.g. ":-0.00007" -> ":0.00007").
     * phylotree.js clamps negative lengths to 0, which degenerates the equal-angle
     * unrooted direction vector and stretches that branch ~800 SVG units.
     */
    function sanitizeNewick(rawNewick) {
        if (!rawNewick) {
            return '';
        }
        return String(rawNewick).replace(/:-(?=[\d.])/g, ':');
    }

    function copyViaExecCommand(text) {
        var $textarea = $('<textarea readonly></textarea>')
            .css({position: 'fixed', top: '-1000px', left: '-1000px'})
            .val(text);
        $('body').append($textarea);
        $textarea[0].select();
        document.execCommand('copy');
        $textarea.remove();
    }

    function copyTextToClipboard(text) {
        if (navigator.clipboard && navigator.clipboard.writeText) {
            return navigator.clipboard.writeText(text).catch(function () {
                copyViaExecCommand(text);
            });
        }
        copyViaExecCommand(text);
        return $.Deferred().resolve().promise();
    }

    function flashButtonText($button, text) {
        if (!$button || !$button.length) {
            return;
        }
        var original = $button.data('tv-original-html');
        if (original === undefined) {
            original = $button.html();
            $button.data('tv-original-html', original);
        }
        $button.text(text);
        clearTimeout($button.data('tv-flash-timer'));
        $button.data('tv-flash-timer', setTimeout(function () {
            $button.html($button.data('tv-original-html'));
        }, 1500));
    }

    function downloadBlob(blob, filename) {
        var url = URL.createObjectURL(blob);
        var $link = $('<a></a>').attr({href: url, download: filename}).appendTo('body');
        $link[0].click();
        $link.remove();
        setTimeout(function () { URL.revokeObjectURL(url); }, 1000);
    }

    /**
     * Parse an internal node support value (bootstrap 0..100, aLRT/SH/posterior 0..1,
     * or compound "0.95/88"). Returns { raw, pct, formatted } or null if non-numeric.
     */
    function parseSupportValue(rawName, usePercentScale) {
        if (rawName === undefined || rawName === null) {
            return null;
        }
        var text = String(rawName).trim();
        if (!text) {
            return null;
        }
        // Single numeric support value (e.g. "0.95", "98", "98.5")
        if (/^-?\d+(\.\d+)?$/.test(text)) {
            var num = parseFloat(text);
            if (isNaN(num) || num < 0) {
                return null;
            }
            var pct = usePercentScale ? num : (num <= 1 ? num * 100 : num);
            var formatted;
            if (num <= 1 && !usePercentScale) {
                formatted = (num === 1 || num === 0) ? String(num) : num.toFixed(2).replace(/0$/, '');
            } else {
                formatted = Math.abs(num - Math.round(num)) < 0.05
                    ? String(Math.round(num))
                    : num.toFixed(1);
            }
            return {raw: num, pct: pct, formatted: formatted};
        }
        // Compound support like "0.95/88" or "88/95"
        var parts = text.split('/');
        if (parts.length === 2 && /^\d+(\.\d+)?$/.test(parts[0].trim()) && /^\d+(\.\d+)?$/.test(parts[1].trim())) {
            var a = parseFloat(parts[0]);
            var b = parseFloat(parts[1]);
            var pctA = a <= 1 ? a * 100 : a;
            var pctB = b <= 1 ? b * 100 : b;
            return {raw: b, pct: Math.min(pctA, pctB), formatted: text};
        }
        return null;
    }

    /**
     * Detect whether a tree's numeric internal support labels are on 0..100 scale
     * (any value > 1) or 0..1 probability/SH-aLRT scale (all values in [0, 1]).
     */
    function detectSupportPercentScale(tree) {
        var anyAboveOne = false;
        tree.nodes.each(function (n) {
            if (!tree.isLeafNode(n) && n.parent && n.data && n.data.name) {
                var t = String(n.data.name).trim();
                if (/^\d+(\.\d+)?$/.test(t) && parseFloat(t) > 1) {
                    anyAboveOne = true;
                }
            }
        });
        return anyAboveOne;
    }

    /**
     * Build a matcher function for tip search. Supports plain case-insensitive
     * substring search, or /pattern/flags regex syntax when wrapped in slashes.
     */
    function buildSearchMatcher(query) {
        var q = $.trim(query || '');
        if (!q) {
            return null;
        }
        if (q.length >= 2 && q.charAt(0) === '/' && q.lastIndexOf('/') > 0) {
            var lastSlash = q.lastIndexOf('/');
            var pattern = q.slice(1, lastSlash);
            var flags = q.slice(lastSlash + 1) || 'i';
            try {
                var re = new RegExp(pattern, flags);
                return function (name) { return re.test(name); };
            } catch (e) {
                // Invalid regex: fall through to literal case-insensitive substring
            }
        }
        var lower = q.toLowerCase();
        return function (name) {
            return String(name || '').toLowerCase().indexOf(lower) !== -1;
        };
    }

    /**
     * Exact tree-diameter midpoint calculation (2-pass BFS on undirected adjacency graph).
     * Works on any rooted/unrooted tree regardless of whether the longest path crosses
     * the current root, and never infinite-loops on zero-length branches.
     * Returns { node, fraction } for phylotree.reroot(node, fraction), or null if
     * the tree has no positive branch lengths.
     */
    function computeExactMidpoint(tree) {
        var allNodes = tree.nodes.descendants();
        if (allNodes.length < 3) {
            return null;
        }

        // Build undirected adjacency list with non-negative branch weights.
        var idMap = new Map();
        var adj = [];
        var totalPositive = 0;
        allNodes.forEach(function (n, i) {
            idMap.set(n, i);
            adj.push([]);
        });

        allNodes.forEach(function (n) {
            if (!n.parent) {
                return;
            }
            var rawBl = tree.branch_length_accessor(n);
            var w = (rawBl !== undefined && rawBl !== null && !isNaN(parseFloat(rawBl)))
                ? Math.max(0, parseFloat(rawBl))
                : 0;
            if (w > 0) {
                totalPositive += w;
            }
            var u = idMap.get(n);
            var p = idMap.get(n.parent);
            adj[u].push({to: p, weight: w});
            adj[p].push({to: u, weight: w});
        });

        if (totalPositive <= 0) {
            return null;
        }

        function farthestFrom(startIdx) {
            var dist = new Array(allNodes.length);
            var prev = new Array(allNodes.length);
            var prevEdge = new Array(allNodes.length);
            for (var i = 0; i < dist.length; i++) {
                dist[i] = -1;
                prev[i] = -1;
                prevEdge[i] = 0;
            }
            dist[startIdx] = 0;
            var stack = [startIdx];
            var bestIdx = startIdx;
            var bestDist = 0;

            while (stack.length) {
                var cur = stack.pop();
                var edges = adj[cur];
                for (var j = 0; j < edges.length; j++) {
                    var nxt = edges[j].to;
                    if (dist[nxt] < 0) {
                        dist[nxt] = dist[cur] + edges[j].weight;
                        prev[nxt] = cur;
                        prevEdge[nxt] = edges[j].weight;
                        if (dist[nxt] > bestDist) {
                            bestDist = dist[nxt];
                            bestIdx = nxt;
                        }
                        stack.push(nxt);
                    }
                }
            }
            return {idx: bestIdx, dist: bestDist, prev: prev, prevEdge: prevEdge};
        }

        // Pass 1: find one endpoint u of a diameter.
        var firstLeafIdx = 0;
        for (var k = 0; k < allNodes.length; k++) {
            if (tree.isLeafNode(allNodes[k])) {
                firstLeafIdx = k;
                break;
            }
        }
        var pass1 = farthestFrom(firstLeafIdx);
        // Pass 2: find opposite endpoint v and reconstruct path u -> ... -> v.
        var pass2 = farthestFrom(pass1.idx);
        if (pass2.dist <= 0) {
            return null;
        }

        var path = [];
        var curIdx = pass2.idx;
        while (curIdx !== -1) {
            path.push(curIdx);
            curIdx = pass2.prev[curIdx];
        }
        path.reverse();

        var half = pass2.dist / 2;
        var acc = 0;
        for (var s = 0; s < path.length - 1; s++) {
            var aIdx = path[s];
            var bIdx = path[s + 1];
            var segLen = pass2.prevEdge[bIdx];
            if (acc + segLen >= half && segLen > 0) {
                var nodeA = allNodes[aIdx];
                var nodeB = allNodes[bIdx];
                var distFromA = half - acc;
                // Identify which of (nodeA, nodeB) is the child in the current hierarchy.
                // phylotree.reroot(child, fraction) keeps `fraction` of child's branch
                // length on child's side of the new root.
                if (nodeB.parent === nodeA) {
                    var fracB = (segLen - distFromA) / segLen;
                    return {node: nodeB, fraction: Math.max(0.001, Math.min(0.999, fracB))};
                }
                if (nodeA.parent === nodeB) {
                    var fracA = distFromA / segLen;
                    return {node: nodeA, fraction: Math.max(0.001, Math.min(0.999, fracA))};
                }
            }
            acc += segLen;
        }
        return null;
    }

    /**
     * Recursively ladderize children of a d3.hierarchy node by leaf count
     * (direction = 'asc' or 'desc'), breaking ties alphabetically by leftmost tip name.
     */
    function ladderizeHierarchy(rootNode, direction) {
        var mult = (direction === 'desc') ? -1 : 1;

        function annotate(node) {
            if (!node.children || !node.children.length) {
                node._tvTipCount = 1;
                node._tvSortKey = (node.data && node.data.name) ? String(node.data.name) : '';
                return;
            }
            var total = 0;
            var bestKey = null;
            for (var i = 0; i < node.children.length; i++) {
                annotate(node.children[i]);
                total += node.children[i]._tvTipCount;
                if (bestKey === null || node.children[i]._tvSortKey < bestKey) {
                    bestKey = node.children[i]._tvSortKey;
                }
            }
            node.children.sort(function (a, b) {
                if (a._tvTipCount !== b._tvTipCount) {
                    return mult * (a._tvTipCount - b._tvTipCount);
                }
                return a._tvSortKey < b._tvSortKey ? -1 : (a._tvSortKey > b._tvSortKey ? 1 : 0);
            });
            node._tvTipCount = total;
            node._tvSortKey = bestKey || '';
        }

        annotate(rootNode);
    }

    function NGPTreeViewer(config) {
        config = config || {};

        // MUST stay a CSS selector string (never a DOM node): phylotree.js 2.6.0's
        // nodeDropdownMenu calls document.querySelector(container) directly.
        this.container = config.container || '#tree_container';
        this.fullscreenTarget = config.fullscreenTarget || null;
        this.cssUrl = config.cssUrl || '/static/phylotree-2.6.0/phylotree.css';
        this.compactCopyFeedback = !!config.compactCopyFeedback;
        this.exportFilename = config.exportFilename || 'tree';
        this.autoFitHeight = config.autoFitHeight !== false;
        this.rowHeightPx = config.rowHeightPx || (this.compactCopyFeedback ? 18 : 22);
        this.defaultWidth = config.width !== undefined ? config.width : 1200;
        this.defaultHeight = config.height !== undefined ? config.height : 800;
        this.defaultFontSize = config.fontSize !== undefined ? config.fontSize : 14;
        this.minAutoHeight = config.minAutoHeight !== undefined ? config.minAutoHeight : this.defaultHeight;
        this.maxAutoHeight = config.maxAutoHeight !== undefined ? config.maxAutoHeight : 2400;

        this.originalNewick = '';
        this.newick = '';
        this.display = null;
        this.tipCount = 0;
        this.isCladogram = false;
        this.showBranchLengths = !!config.showBranchLengths;
        this.supportThreshold = 0;       // 0..100 (0 = show all)
        this.supportStyle = 'numbers';   // 'numbers' | 'dots'
        this.supportPercentScale = true; // auto-detected per tree
        this.ladderizeDir = null;        // null -> 'asc' -> 'desc'
        this.searchQuery = '';
        this._searchMatcher = null;
        this._matchedTipCount = 0;
        this._userAdjustedWidth = false;
        this._userAdjustedHeight = false;
        this._customNodeStyler = (typeof config.nodeStyler === 'function') ? config.nodeStyler : null;
        this._onTreeChange = (typeof config.onTreeChange === 'function') ? config.onTreeChange : null;
        this.$toolbar = null;
        this.enableUrlState = config.enableUrlState !== false;
        this._urlStateApplied = false;

        // Metadata / clade annotations: tipName -> { color, group }
        this.tipAnnotations = {};
        this.legendItems = []; // [{ group, color }]
        this.legendTitle = 'Groups';
        this.metadataStrips = []; // [{ name, values: { tipName: { label, color } }, legend: [{ label, color }] }]
        this.activeColor = '#3b6998';

        var self = this;

        /**
         * Custom edge-styler drawing branch-length text labels as siblings inside
         * <g class="phylotree-container"> (never as invalid children of <path>),
         * plus coloring branches when all descendant tips share an annotated color.
         * Guarded against phylotree 2.6.0's broken refresh() arrow-function bug.
         */
        this._branchLengthStyler = function (element, edgeDatum) {
            var node = element && element.node && element.node();
            if (!node || typeof node.querySelectorAll !== 'function') {
                return;
            }
            // Color branch if target is an annotated leaf or a monophyletic annotated clade.
            var branchColor = null;
            if (edgeDatum && edgeDatum.target && Object.keys(self.tipAnnotations).length) {
                var target = edgeDatum.target;
                if (this.phylotree.isLeafNode(target)) {
                    var leafAnn = target.data && self.tipAnnotations[target.data.name];
                    if (leafAnn) branchColor = leafAnn.color;
                } else {
                    var leaves = this.phylotree.selectAllDescendants(target, true, false);
                    if (leaves && leaves.length) {
                        var firstAnn = leaves[0].data && self.tipAnnotations[leaves[0].data.name];
                        if (firstAnn) {
                            var allSame = true;
                            for (var li = 1; li < leaves.length; li++) {
                                var a = leaves[li].data && self.tipAnnotations[leaves[li].data.name];
                                if (!a || a.color !== firstAnn.color) {
                                    allSame = false;
                                    break;
                                }
                            }
                            if (allSame) branchColor = firstAnn.color;
                        }
                    }
                }
            }
            element.style('stroke', branchColor || null);
            element.style('stroke-width', branchColor ? '2.2px' : null);

            var parent = this.svg.select('.' + this.css_classes['tree-container']);
            parent.selectAll('.branch-length-label')
                .filter(function (d) { return d === edgeDatum; })
                .remove();
            var length = (edgeDatum.target && edgeDatum.target._tvOrigBl !== undefined)
                ? edgeDatum.target._tvOrigBl
                : this.phylotree.branch_length_accessor(edgeDatum.target);
            if (self.showBranchLengths && length !== undefined) {
                var isRectangular = !this.radial() && !this.unrooted();
                var labelY = isRectangular
                    ? edgeDatum.target.x - 3
                    : (edgeDatum.source.x + edgeDatum.target.x) / 2 - 3;
                parent.append('text')
                    .datum(edgeDatum)
                    .attr('class', 'branch-length-label')
                    .attr('x', (edgeDatum.source.y + edgeDatum.target.y) / 2)
                    .attr('y', labelY)
                    .text(parseFloat(length).toFixed(3));
            }
        };

        /**
         * Combined node-styler handling:
         *   1. Support value formatting, threshold filtering, and scientific color-coding
         *   2. Tip search highlighting / dimming
         *   3. Caller-provided nodeStyler (e.g., BLAST query highlight)
         */
        this._combinedNodeStyler = function (element, nodeDatum) {
            var domNode = element && element.node && element.node();
            if (!domNode || typeof domNode.querySelectorAll !== 'function') {
                return;
            }
            var isLeaf = this.phylotree.isLeafNode(nodeDatum);
            var textSel = element.select('text');
            var requestedFont = self.options['font-size'] || 12;

            if (!isLeaf) {
                if (this.alignTips()) {
                    // phylotree.js 2.6.0 applies shiftTip() and branch-tracer lines
                    // to every labeled node, accidentally aligning internal bootstrap
                    // support labels out to the tip column. Keep internal labels pinned
                    // at their node and remove their spurious tracer lines.
                    element.selectAll('.' + this.css_classes['branch-tracer']).remove();
                    if (!textSel.empty()) {
                        textSel.attr(
                            'transform',
                            (this.radial() || this.unrooted())
                                ? this.d3PhylotreeSvgRotate(nodeDatum.text_angle)
                                : null
                        );
                    }
                }
                element.selectAll('.tv-support-dot').remove();
                if (self.options['internal-names'] && nodeDatum.data && nodeDatum.data.name) {
                    var supportFont = Math.max(7, Math.round(requestedFont * 0.85));
                    var rawIntName = String(nodeDatum.data.name).trim();
                    if (!nodeDatum.parent && rawIntName.toLowerCase() === 'root') {
                        if (!textSel.empty()) textSel.style('display', 'none');
                    } else {
                        var parsed = parseSupportValue(rawIntName, self.supportPercentScale);
                        if (parsed) {
                            var passes = !(self.supportThreshold > 0 && parsed.pct < self.supportThreshold);
                            if (self.supportStyle === 'dots') {
                                if (!textSel.empty()) {
                                    textSel.style('display', 'none');
                                }
                                if (passes) {
                                    var dotCls = parsed.pct >= 90
                                        ? 'tv-support-dot tv-support-dot-high'
                                        : (parsed.pct >= 70 ? 'tv-support-dot tv-support-dot-mid' : 'tv-support-dot tv-support-dot-low');
                                    var dot = element.append('circle')
                                        .attr('class', dotCls)
                                        .attr('r', parsed.pct >= 90 ? 4.8 : (parsed.pct >= 70 ? 4.3 : 3.9));
                                    dot.append('title').text('Support: ' + parsed.formatted);
                                }
                            } else if (!textSel.empty()) {
                                textSel
                                    .style('font-size', supportFont + 'px')
                                    .attr('dy', supportFont * 0.33)
                                    .text(parsed.formatted);
                                if (!passes) {
                                    textSel.style('display', 'none');
                                } else {
                                    textSel.style('display', null)
                                        .classed('tv-support-label', true)
                                        .classed('tv-support-high', parsed.pct >= 90)
                                        .classed('tv-support-mid', parsed.pct >= 70 && parsed.pct < 90)
                                        .classed('tv-support-low', parsed.pct < 70);
                                }
                            }
                        } else if (!textSel.empty()) {
                            textSel
                                .style('font-size', supportFont + 'px')
                                .attr('dy', supportFont * 0.33);
                        }
                    }
                }
            } else {
                // Enforce the user's requested tip font size directly: phylotree.js 2.6.0
                // silently clamps `this.shown_font_size` both to `this.scales[0]` (on dense
                // trees) and to keep `label_width <= 50%` of width (on long taxon names),
                // making the tip font-size slider appear stuck on many real trees.
                if (!textSel.empty()) {
                    textSel
                        .style('font-size', requestedFont + 'px')
                        .attr('dy', requestedFont * 0.33);
                    var tipName = nodeDatum.data && nodeDatum.data.name;
                    var tipAnn = tipName ? self.tipAnnotations[tipName] : null;
                    if (tipAnn && tipAnn.color) {
                        textSel.style('fill', tipAnn.color).style('font-weight', '600');
                    } else {
                        textSel.style('fill', null).style('font-weight', null);
                    }
                }
                var matcher = self._searchMatcher;
                if (matcher) {
                    var matched = matcher(nodeDatum.data && nodeDatum.data.name);
                    textSel
                        .classed('tv-search-match', matched)
                        .classed('tv-search-dim', !matched);
                } else {
                    textSel
                        .classed('tv-search-match', false)
                        .classed('tv-search-dim', false);
                }
            }

            if (self._customNodeStyler) {
                self._customNodeStyler.call(this, element, nodeDatum);
            }
        };

        this.options = $.extend({
            container: this.container,
            width: this.defaultWidth,
            height: this.defaultHeight,
            // responsive: false keeps width/height as independent literal SVG attributes.
            responsive: false,
            // scaling: true = Phylogram (branch lengths scaled); false = Cladogram (equal spacing).
            scaling: true,
            'show-scale': config.showScale !== undefined ? config.showScale : true,
            selectable: true,
            collapsible: true,
            reroot: true,
            hide: true,
            // brush: false avoids competing with zoom drag-to-pan on plain mouse drag.
            brush: false,
            zoom: config.zoom !== undefined ? config.zoom : true,
            'font-size': this.defaultFontSize,
            'align-tips': false,
            'is-radial': false,
            'is-unrooted': false,
            'internal-names': false,
            // fit-to-size ties rendered extent to width/height and allows font-size to scale freely.
            'left-right-spacing': 'fit-to-size',
            'top-bottom-spacing': 'fit-to-size',
            'edge-styler': this._branchLengthStyler,
            'node-styler': this._combinedNodeStyler
        }, config.phylotreeOptions || {});

        if (config.toolbar) {
            this.bindToolbar(config.toolbar);
        }
    }

    NGPTreeViewer.sanitizeNewick = sanitizeNewick;

    NGPTreeViewer.prototype._computeAutoFitHeight = function (tipCount) {
        var ideal = Math.round((tipCount * this.rowHeightPx + 60) / 10) * 10;
        return Math.max(this.minAutoHeight, Math.min(this.maxAutoHeight, ideal));
    };

    NGPTreeViewer.prototype._syncSliderControls = function () {
        if (!this.$toolbar) {
            return;
        }
        var w = this.options.width;
        var h = this.options.height;
        var f = this.options['font-size'];
        this.$toolbar.find('[data-tv-action="font-size"]').val(f);
        this.$toolbar.find('[data-tv-readout="font-size"]').text(f + 'px');
        this.$toolbar.find('[data-tv-action="width"]').val(w);
        this.$toolbar.find('[data-tv-readout="width"]').text(w);
        this.$toolbar.find('[data-tv-action="height"]').val(h);
        this.$toolbar.find('[data-tv-readout="height"]').text(h);
    };

    NGPTreeViewer.prototype._updateSearchState = function () {
        this._searchMatcher = buildSearchMatcher(this.searchQuery);
        var matched = 0;
        var total = this.tipCount;
        if (this.display && this.display.phylotree) {
            var tips = this.display.phylotree.getTips();
            total = tips.length;
            this.tipCount = total;
            if (this._searchMatcher) {
                for (var i = 0; i < tips.length; i++) {
                    if (this._searchMatcher(tips[i].data && tips[i].data.name)) {
                        matched++;
                    }
                }
            }
        }
        this._matchedTipCount = matched;

        if (this.$toolbar) {
            var $count = this.$toolbar.find('[data-tv-role="search-count"]');
            var $selectBtn = this.$toolbar.find('[data-tv-action="select-matches"]');
            if (this._searchMatcher) {
                $count.text(matched + '/' + total).show()
                    .toggleClass('tv-search-count-zero', matched === 0);
                $selectBtn.prop('disabled', matched === 0).show();
            } else {
                $count.text('').hide().removeClass('tv-search-count-zero');
                $selectBtn.prop('disabled', true).hide();
            }
        }
    };

    NGPTreeViewer.prototype.setPendingNewick = function (rawNewick) {
        var clean = sanitizeNewick(rawNewick);
        this.originalNewick = clean;
        this.newick = clean;
        this.ladderizeDir = null;
        this._userAdjustedWidth = false;
        this._userAdjustedHeight = false;

        if (clean) {
            try {
                var probe = new window.phylotree.phylotree(clean);
                this.tipCount = probe.getTips().length;
                this.supportPercentScale = detectSupportPercentScale(probe);
                if (this.autoFitHeight) {
                    this.options.height = this._computeAutoFitHeight(this.tipCount);
                    this._syncSliderControls();
                }
            } catch (e) {
                // Let rebuild() handle/surface parse issues cleanly.
            }
        }
        return this;
    };

    NGPTreeViewer.prototype.setNewick = function (rawNewick) {
        this.setPendingNewick(rawNewick);
        if (this.enableUrlState && !this._urlStateApplied) {
            this._urlStateApplied = true;
            this._applyStateFromUrlHash();
        }
        return this.rebuild();
    };

    NGPTreeViewer.prototype.rebuild = function () {
        if (!this.newick) {
            return null;
        }
        var $container = $(this.container);
        if (!$container.length) {
            return null;
        }
        // Cap initial width to the visible container width (unless the user
        // explicitly dragged the Width slider) so the tree fits cleanly with
        // no unintended horizontal scrollbar on narrower screens.
        if (!this._userAdjustedWidth) {
            var availW = Math.floor($container[0].clientWidth || 0);
            if (availW >= 400 && this.options.width > availW) {
                this.options.width = Math.max(400, Math.floor((availW - 8) / 10) * 10);
            }
        }
        $container.empty();
        var tree;
        try {
            tree = new window.phylotree.phylotree(this.newick);
        } catch (e) {
            $container.html('<div class="alert alert-warning m-3 mb-0 small">Unable to parse phylogenetic tree (invalid Newick format).</div>');
            this.display = null;
            return null;
        }
        this.tipCount = tree.getTips().length;
        this.supportPercentScale = detectSupportPercentScale(tree);

        if (this.isCladogram) {
            // phylotree.js 2.6.0's built-in `scaling: false` has a bug in tree_layout()
            // where `this.max_depth` is still 1 during layout (computed only afterward),
            // folding leaf branches backwards from internal nodes at depth > 1.
            // Instead, keep scaling: true and assign clean cladogram branch lengths on
            // this rendered tree instance (preserving true branch lengths in _tvOrigBl
            // and leaving this.newick untouched).
            var maxDepth = 1;
            tree.nodes.each(function (n) {
                n._tvOrigBl = tree.branch_length_accessor(n);
                if (n.depth > maxDepth) {
                    maxDepth = n.depth;
                }
            });
            var isUnrooted = !!this.options['is-unrooted'];
            tree.setBranchLength(function (n) {
                if (!n.parent) {
                    return undefined;
                }
                if (isUnrooted || !tree.isLeafNode(n)) {
                    return 1;
                }
                return Math.max(1, maxDepth - n.parent.depth);
            });
        }

        var renderOpts = $.extend({}, this.options, {
            container: this.container,
            scaling: true,
            // Disable phylotree.js 2.6.0's built-in scale bar: its linear range
            // omits label_width (~50% wrong scale), circular overlaps the tree,
            // unrooted hardcodes null, and zoom never updates it. We draw our own
            // exact, zoom-aware scale bar in _drawScaleBar() across all 3 layouts.
            'show-scale': false
        });
        this.display = tree.render(renderOpts);
        $container.append(this.display.show());
        if (typeof this.display.handle_node_click === 'function') {
            var origHandleClick = this.display.handle_node_click.bind(this.display);
            var selfRef = this;
            this.display.handle_node_click = function (node, event) {
                origHandleClick(node, event);
                if (node && event) {
                    selfRef._clampContextMenu(event);
                }
            };
        }
        if (typeof this.display.update === 'function') {
            var origUpdate = this.display.update.bind(this.display);
            var selfUpd = this;
            this.display.update = function (transitions) {
                var res = origUpdate(transitions);
                if (!selfUpd._inWrappedUpdate) {
                    selfUpd._inWrappedUpdate = true;
                    try {
                        if (!selfUpd.isCladogram && selfUpd.display && selfUpd.display.phylotree) {
                            selfUpd.newick = sanitizeNewick(selfUpd.display.phylotree.getNewick());
                        }
                        selfUpd._drawMetadataStrips();
                        selfUpd._drawLegend();
                        selfUpd._notifyTreeChange();
                    } finally {
                        selfUpd._inWrappedUpdate = false;
                    }
                }
                return res;
            };
        }
        this._drawScaleBar(1);
        this._drawMetadataStrips();
        this._drawLegend();
        if (this.display.zoomBehavior) {
            var self = this;
            this.display.zoomBehavior.on('zoom.ngptv-scale', function (event) {
                var k = (event && event.transform && event.transform.k) ? event.transform.k : 1;
                self._drawScaleBar(k);
            });
        }
        this._updateSearchState();
        this._syncSliderControls();
        this._notifyTreeChange();
        return this.display;
    };

    NGPTreeViewer.prototype._notifyTreeChange = function () {
        if (this._onTreeChange) {
            try {
                this._onTreeChange(this);
            } catch (e) {
                // Keep viewer resilient to consumer callback errors.
            }
        }
    };

    /**
     * Measure the exact rendered pixel-per-branch-length-unit ratio directly from
     * the laid-out edges of the current Linear, Circular, or Unrooted tree.
     */
    NGPTreeViewer.prototype._computePixelsPerBranchUnit = function () {
        if (!this.display || !this.display.links || this.isCladogram) {
            return null;
        }
        var isRadial = this.display.radial();
        var isUnrooted = this.display.unrooted();
        var ratios = [];
        var links = this.display.links;
        for (var i = 0; i < links.length; i++) {
            var e = links[i];
            if (!e || !e.source || !e.target) {
                continue;
            }
            var rawBl = this.display.phylotree.branch_length_accessor(e.target);
            var bl = parseFloat(rawBl);
            if (!isFinite(bl) || bl <= 1e-9) {
                continue;
            }
            var pxLen = 0;
            if (isUnrooted) {
                pxLen = Math.hypot(
                    (e.target.y || 0) - (e.source.y || 0),
                    (e.target.x || 0) - (e.source.x || 0)
                );
            } else if (isRadial) {
                pxLen = Math.abs((e.target.radius || 0) - (e.source.radius || 0));
            } else {
                pxLen = Math.abs((e.target.y || 0) - (e.source.y || 0));
            }
            if (isFinite(pxLen) && pxLen > 0.5) {
                ratios.push(pxLen / bl);
            }
        }
        if (!ratios.length) {
            return null;
        }
        // Median ratio is immune to any single tiny/clamped edge artifact.
        ratios.sort(function (a, b) { return a - b; });
        return ratios[Math.floor(ratios.length / 2)];
    };

    function pickNiceScaleStep(targetUnits) {
        if (!isFinite(targetUnits) || targetUnits <= 0) {
            return null;
        }
        var exp = Math.floor(Math.log10(targetUnits));
        var base = Math.pow(10, exp);
        var candidates = [1, 2, 5, 10];
        var best = candidates[0] * base;
        var bestErr = Math.abs(Math.log(best / targetUnits));
        for (var i = 1; i < candidates.length; i++) {
            var val = candidates[i] * base;
            var err = Math.abs(Math.log(val / targetUnits));
            if (err < bestErr) {
                best = val;
                bestErr = err;
            }
        }
        return best;
    }

    function formatScaleValue(val) {
        if (val >= 1) {
            return String(Number(val.toPrecision(4)));
        }
        if (val >= 1e-4) {
            return val.toFixed(Math.max(0, -Math.floor(Math.log10(val)) + 1)).replace(/\.?0+$/, '');
        }
        return val.toExponential(1);
    }

    /**
     * Draw (or refresh on zoom) an exact, non-overlapping phylogenetic scale bar
     * in the top-left corner of the SVG for Linear, Circular, and Unrooted modes.
     */
    NGPTreeViewer.prototype._drawScaleBar = function (zoomK) {
        if (!this.display || !this.display.svg) {
            return;
        }
        var svg = this.display.svg;
        svg.selectAll('.tv-scale-bar').remove();
        if (this.isCladogram || !this.options['show-scale']) {
            return;
        }
        var basePxPerUnit = this._computePixelsPerBranchUnit();
        if (!basePxPerUnit) {
            return;
        }
        var k = (isFinite(zoomK) && zoomK > 0) ? zoomK : 1;
        var livePxPerUnit = basePxPerUnit * k;
        var targetPx = this.compactCopyFeedback ? 75 : 95;
        var stepUnits = pickNiceScaleStep(targetPx / livePxPerUnit);
        if (!stepUnits) {
            return;
        }
        var barPx = stepUnits * livePxPerUnit;
        // Clamp extreme zoom levels so the bar stays legible inside the corner pill.
        if (barPx < 24 || barPx > 260) {
            var altStep = pickNiceScaleStep(Math.max(40, Math.min(140, targetPx)) / livePxPerUnit);
            if (altStep) {
                stepUnits = altStep;
                barPx = stepUnits * livePxPerUnit;
            }
        }
        if (!isFinite(barPx) || barPx <= 4) {
            return;
        }

        var padX = 10;
        var padY = 6;
        var pillW = Math.max(barPx + padX * 2, 60);
        var pillH = 30;
        var barX0 = (pillW - barPx) / 2;
        var barX1 = barX0 + barPx;
        var barY = 22;

        var g = svg.append('g')
            .attr('class', 'tv-scale-bar')
            .attr('transform', 'translate(10, 8)')
            .style('pointer-events', 'none');

        g.append('rect')
            .attr('class', 'tv-scale-bg')
            .attr('x', 0)
            .attr('y', 0)
            .attr('width', pillW)
            .attr('height', pillH)
            .attr('rx', 5);

        g.append('line')
            .attr('class', 'tv-scale-line')
            .attr('x1', barX0).attr('y1', barY)
            .attr('x2', barX1).attr('y2', barY);
        g.append('line')
            .attr('class', 'tv-scale-line')
            .attr('x1', barX0).attr('y1', barY - 4)
            .attr('x2', barX0).attr('y2', barY + 1);
        g.append('line')
            .attr('class', 'tv-scale-line')
            .attr('x1', barX1).attr('y1', barY - 4)
            .attr('x2', barX1).attr('y2', barY + 1);

        g.append('text')
            .attr('class', 'tv-scale-label')
            .attr('x', pillW / 2)
            .attr('y', 14)
            .attr('text-anchor', 'middle')
            .text(formatScaleValue(stepUnits));
    };

    var METADATA_PALETTE = [
        '#3b6998', '#2a8f7a', '#d98a3c', '#c0392b',
        '#7c5cbf', '#1f8a5b', '#c25b8c', '#475569',
        '#2b7bb9', '#a6761d'
    ];

    NGPTreeViewer.prototype._rebuildLegendItems = function () {
        var seen = {};
        var items = [];
        var keys = Object.keys(this.tipAnnotations);
        for (var i = 0; i < keys.length; i++) {
            var ann = this.tipAnnotations[keys[i]];
            if (!ann || !ann.group) continue;
            if (!seen[ann.group]) {
                seen[ann.group] = true;
                items.push({group: ann.group, color: ann.color});
            }
        }
        this.legendItems = items;
    };

    NGPTreeViewer.prototype._clampContextMenu = function (event) {
        var containerEl = $(this.container)[0];
        if (!containerEl) {
            return;
        }
        var menuEl = containerEl.querySelector('#d3_layout_phylotree_context_menu');
        if (!menuEl || menuEl.style.display === 'none') {
            return;
        }
        var pad = 8;
        var rect = containerEl.getBoundingClientRect();
        var containerW = containerEl.clientWidth || rect.width;
        var containerH = containerEl.clientHeight || rect.height;

        // Reset any previous max-height constraint before measuring natural menu size.
        menuEl.style.maxHeight = '';
        menuEl.style.overflowY = '';
        if (containerH > pad * 2) {
            menuEl.style.maxHeight = (containerH - pad * 2) + 'px';
            menuEl.style.overflowY = 'auto';
        }

        var menuW = menuEl.offsetWidth || 180;
        var menuH = menuEl.offsetHeight || 160;
        var clickX = event.clientX - rect.left;
        var clickY = event.clientY - rect.top;

        var left = clickX + 12;
        if (left + menuW > containerW - pad) {
            left = clickX - menuW - 12;
        }
        left = Math.max(pad, Math.min(left, containerW - menuW - pad));

        var top = clickY;
        if (top + menuH > containerH - pad) {
            top = clickY - menuH;
        }
        top = Math.max(pad, Math.min(top, containerH - menuH - pad));

        menuEl.style.left = Math.round(left) + 'px';
        menuEl.style.top = Math.round(top) + 'px';
    };

    NGPTreeViewer.prototype._getVisibleWidth = function () {
        var $container = $(this.container);
        if ($container.length && $container[0].clientWidth > 0) {
            return $container[0].clientWidth;
        }
        if (this.display && this.display.svg) {
            return parseFloat(this.display.svg.attr('width')) || this.options.width || 800;
        }
        return this.options.width || 800;
    };

    NGPTreeViewer.prototype._repositionLegend = function () {
        if (!this.display || !this.display.svg) {
            return;
        }
        var legend = this.display.svg.select('.tv-legend');
        if (legend.empty()) {
            return;
        }
        var boxW = parseFloat(legend.attr('data-tv-legend-w')) || 140;
        var visibleW = this._getVisibleWidth();
        var posX = Math.max(10, visibleW - boxW - 12);
        legend.attr('transform', 'translate(' + posX + ', 10)');
    };

    NGPTreeViewer.prototype._drawMetadataStrips = function () {
        if (!this.display || !this.display.svg) {
            return;
        }
        var treeG = this.display.svg.select('.' + this.display.css_classes['tree-container']);
        if (treeG.empty()) {
            return;
        }
        treeG.selectAll('.tv-metadata-strips').remove();
        if (!this.metadataStrips || !this.metadataStrips.length || this.display.radial() || this.display.unrooted()) {
            return;
        }
        // Measure rightmost tip label x inside .phylotree-container
        var maxRight = 0;
        var tipNodes = [];
        var treeNode = treeG.node();
        if (!treeNode) {
            return;
        }
        var leaves = this.display.phylotree.getTips();
        var leafByName = {};
        for (var i = 0; i < leaves.length; i++) {
            var ln = leaves[i];
            if (ln.data && ln.data.name) {
                leafByName[ln.data.name] = ln;
            }
        }
        var leafEls = treeNode.querySelectorAll('g.node[data-node-name]');
        var ys = [];
        for (var e = 0; e < leafEls.length; e++) {
            var el = leafEls[e];
            var nm = el.getAttribute('data-node-name');
            if (!nm || !leafByName[nm]) continue;
            try {
                var bb = el.getBBox();
                var m = el.getAttribute('transform') || '';
                var tm = m.match(/translate\(\s*([-\d.]+)[,\s]+([-\d.]+)/);
                var tx = tm ? parseFloat(tm[1]) : 0;
                var ty = tm ? parseFloat(tm[2]) : (leafByName[nm].x || 0);
                var rightEdge = tx + bb.x + bb.width;
                if (rightEdge > maxRight) maxRight = rightEdge;
                tipNodes.push({ name: nm, y: ty });
                ys.push(ty);
            } catch (err) {
                // Skip if SVG is hidden
            }
        }
        if (!tipNodes.length) {
            return;
        }
        ys.sort(function (a, b) { return a - b; });
        var minStep = 14;
        if (ys.length > 1) {
            var diffs = [];
            for (var yi = 1; yi < ys.length; yi++) {
                var d = ys[yi] - ys[yi - 1];
                if (d > 1) diffs.push(d);
            }
            if (diffs.length) {
                diffs.sort(function (a, b) { return a - b; });
                minStep = Math.max(8, Math.min(24, diffs[Math.floor(diffs.length / 2)]));
            }
        }
        var cellH = Math.max(6, minStep - 2);
        var stripW = 13;
        var stripGap = 4;
        var startX = maxRight + 14;
        var topY = ys[0];
        var bottomY = ys[ys.length - 1];
        var putHeadersBelow = topY < 36;

        var stripsG = treeG.append('g').attr('class', 'tv-metadata-strips');
        for (var s = 0; s < this.metadataStrips.length; s++) {
            var strip = this.metadataStrips[s];
            var colX = startX + s * (stripW + stripGap);
            var hdrX = colX + stripW / 2;
            var hdrY = putHeadersBelow ? (bottomY + cellH / 2 + 10) : (topY - cellH / 2 - 4);
            var hdrText = putHeadersBelow
                ? (strip.name.length > 3 ? strip.name.slice(0, 3) : strip.name)
                : (strip.name.length > 14 ? strip.name.slice(0, 13) + '…' : strip.name);
            var hdr = stripsG.append('text')
                .attr('class', 'tv-strip-header')
                .attr('x', hdrX)
                .attr('y', hdrY)
                .attr('text-anchor', putHeadersBelow ? 'middle' : 'start')
                .text(hdrText);
            if (!putHeadersBelow) {
                hdr.attr('transform', 'rotate(-35,' + hdrX + ',' + hdrY + ')');
            }
            hdr.append('title').text(strip.name);

            for (var t = 0; t < tipNodes.length; t++) {
                var tn = tipNodes[t];
                var entry = strip.values[tn.name];
                if (!entry) continue;
                var cell = stripsG.append('rect')
                    .attr('class', 'tv-strip-cell')
                    .attr('x', colX)
                    .attr('y', tn.y - cellH / 2)
                    .attr('width', stripW)
                    .attr('height', cellH)
                    .attr('rx', 2)
                    .attr('fill', entry.color);
                cell.append('title').text(tn.name + ' — ' + strip.name + ': ' + entry.label);
            }
        }
    };

    NGPTreeViewer.prototype._drawLegend = function () {
        if (!this.display || !this.display.svg) {
            return;
        }
        var svg = this.display.svg;
        svg.selectAll('.tv-legend').remove();
        var sections = [];
        if (this.legendItems && this.legendItems.length) {
            sections.push({
                title: this.legendTitle || 'Groups',
                shape: 'circle',
                items: this.legendItems.map(function (it) { return { label: it.group, color: it.color }; })
            });
        }
        if (this.metadataStrips && this.metadataStrips.length) {
            for (var s = 0; s < this.metadataStrips.length; s++) {
                var st = this.metadataStrips[s];
                if (st.legend && st.legend.length) {
                    sections.push({
                        title: st.name,
                        shape: 'rect',
                        items: st.legend.slice(0, 10)
                    });
                }
            }
        }
        if (!sections.length) {
            return;
        }
        var maxChars = 6;
        var totalRows = 0;
        for (var si = 0; si < sections.length; si++) {
            if (sections[si].title.length > maxChars) maxChars = sections[si].title.length;
            for (var ii = 0; ii < sections[si].items.length; ii++) {
                if (sections[si].items[ii].label.length > maxChars) {
                    maxChars = sections[si].items[ii].label.length;
                }
            }
            totalRows += sections[si].items.length;
        }
        var boxW = Math.max(112, Math.min(240, maxChars * 6.8 + 38));
        var rowH = 17;
        var headerH = 22;
        var boxH = 8 + sections.length * headerH + totalRows * rowH + (sections.length - 1) * 4;
        // Anchor to the visible viewport width (not options.width) so increasing W
        // never pushes the legend outside the viewport.
        var visibleW = this._getVisibleWidth();
        var posX = Math.max(10, visibleW - boxW - 12);

        var g = svg.append('g')
            .attr('class', 'tv-legend')
            .attr('data-tv-legend-w', boxW)
            .attr('transform', 'translate(' + posX + ', 10)')
            .style('pointer-events', 'none');

        g.append('rect')
            .attr('class', 'tv-legend-bg')
            .attr('x', 0).attr('y', 0)
            .attr('width', boxW).attr('height', boxH)
            .attr('rx', 6);

        var curY = 16;
        for (var sc = 0; sc < sections.length; sc++) {
            var sec = sections[sc];
            if (sc > 0) {
                g.append('line')
                    .attr('x1', 8).attr('x2', boxW - 8)
                    .attr('y1', curY - 12).attr('y2', curY - 12)
                    .attr('stroke', '#e2e8f0').attr('stroke-width', 1);
            }
            g.append('text')
                .attr('class', 'tv-legend-title')
                .attr('x', 10).attr('y', curY)
                .text(sec.title.length > 26 ? sec.title.slice(0, 25) + '…' : sec.title);
            curY += 16;
            for (var j = 0; j < sec.items.length; j++) {
                var item = sec.items[j];
                if (sec.shape === 'rect') {
                    g.append('rect')
                        .attr('x', 11).attr('y', curY - 9)
                        .attr('width', 9).attr('height', 9)
                        .attr('rx', 2)
                        .attr('fill', item.color);
                } else {
                    g.append('circle')
                        .attr('cx', 15).attr('cy', curY - 4)
                        .attr('r', 4.5)
                        .attr('fill', item.color);
                }
                g.append('text')
                    .attr('class', 'tv-legend-text')
                    .attr('x', 26).attr('y', curY)
                    .text(item.label.length > 26 ? item.label.slice(0, 25) + '…' : item.label);
                curY += rowH;
            }
            curY += 10;
        }
    };

    NGPTreeViewer.prototype.colorSelectedClade = function (color, label) {
        var names = this.getSelectedTipNames();
        if (!names.length) {
            this._setAnnotateStatus('Select a tip or clade on the tree first.', true);
            return 0;
        }
        var chosen = color || this.activeColor || '#3b6998';
        var groupName = $.trim(label || '') || ('Clade ' + (this.legendItems.length + 1));
        for (var i = 0; i < names.length; i++) {
            this.tipAnnotations[names[i]] = {color: chosen, group: groupName};
        }
        this._rebuildLegendItems();
        if (this.display) {
            this.display.layout();
            this._drawLegend();
        }
        this._notifyTreeChange();
        this._setAnnotateStatus('Colored ' + names.length + ' tip' + (names.length === 1 ? '' : 's') + ' as "' + groupName + '".', false);
        return names.length;
    };

    NGPTreeViewer.prototype.rerootOnSelection = function ($button) {
        if (!this.display || !this.display.phylotree) {
            return null;
        }
        var selected = this.display.getSelection();
        if (!selected || !selected.length) {
            this._setAnnotateStatus('Click a tip or internal node to use as outgroup first.', true);
            return null;
        }
        // Pick the shallowest selected node that has a parent (not the root itself).
        var target = null;
        for (var i = 0; i < selected.length; i++) {
            if (selected[i] && selected[i].parent) {
                if (!target || selected[i].depth < target.depth) {
                    target = selected[i];
                }
            }
        }
        if (!target) {
            this._setAnnotateStatus('Cannot reroot on the existing root node.', true);
            return null;
        }
        try {
            if (this.isCladogram) {
                // Re-locate node by descendant tip set on the real-branch-length tree.
                var targetTips = this.display.phylotree.isLeafNode(target)
                    ? [target.data.name]
                    : this.display.phylotree.selectAllDescendants(target, true, false).map(function (l) { return l.data.name; });
                var targetSet = targetTips.slice().sort().join('\0');
                var realTree = new window.phylotree.phylotree(this.newick);
                var matchedNode = null;
                realTree.nodes.each(function (n) {
                    if (matchedNode || !n.parent) return;
                    var tips = realTree.isLeafNode(n)
                        ? [n.data.name]
                        : realTree.selectAllDescendants(n, true, false).map(function (l) { return l.data.name; });
                    if (tips.slice().sort().join('\0') === targetSet) {
                        matchedNode = n;
                    }
                });
                if (!matchedNode) {
                    this._setAnnotateStatus('Could not locate selected branch for rerooting.', true);
                    return null;
                }
                realTree.reroot(matchedNode, 0.5);
                this.newick = sanitizeNewick(realTree.getNewick());
            } else {
                this.display.phylotree.reroot(target, 0.5);
                this.newick = sanitizeNewick(this.display.phylotree.getNewick());
            }
            this.rebuild();
            flashButtonText($button, 'Rerooted!');
            this._setAnnotateStatus('Tree rerooted on selected outgroup.', false);
        } catch (e) {
            this._setAnnotateStatus('Unable to reroot on that branch.', true);
        }
        return this.display;
    };

    NGPTreeViewer.prototype.applyMetadataTable = function (rawText) {
        var text = String(rawText || '').trim();
        if (!text) {
            this._setAnnotateStatus('Paste or upload a 2-column TSV/CSV table (taxon, group).', true);
            return 0;
        }
        // Allow compact single-line semicolon-separated paste ("A,Grp1; B,Grp2") as well as lines.
        var lines = text.indexOf('\n') !== -1 ? text.split(/\r?\n/) : text.split(/;+/);
        var rows = [];
        for (var i = 0; i < lines.length; i++) {
            var line = $.trim(lines[i]);
            if (!line || line.charAt(0) === '#') continue;
            var sep = line.indexOf('\t') !== -1 ? '\t' : ',';
            var cols = line.split(sep).map(function (c) { return $.trim(c).replace(/^["']|["']$/g, ''); });
            if (cols.length >= 2 && cols[0] && cols[1]) {
                rows.push(cols);
            }
        }
        if (!rows.length) {
            this._setAnnotateStatus('No valid "taxon, group" rows found.', true);
            return 0;
        }
        var tipMap = {};
        var totalTips = 0;
        if (this.display && this.display.phylotree) {
            var tips = this.display.phylotree.getTips();
            totalTips = tips.length;
            for (var t = 0; t < tips.length; t++) {
                var nm = tips[t].data && tips[t].data.name;
                if (nm) {
                    tipMap[nm] = nm;
                    tipMap[nm.toLowerCase()] = nm;
                }
            }
        }
        // Skip header row if first cell isn't a tip name and second cell looks like a column title.
        var startIdx = 0;
        var headerRow = null;
        if (rows.length > 1 && !tipMap[rows[0][0]] && !tipMap[rows[0][0].toLowerCase()]) {
            headerRow = rows[0];
            this.legendTitle = rows[0][1] || 'Groups';
            startIdx = 1;
        } else {
            this.legendTitle = 'Groups';
        }

        // Detect whether column 3 is an explicit hex color (legacy 3-col mode) or extra metadata strips.
        var maxCols = 0;
        var col3IsHex = false;
        for (var ci = startIdx; ci < rows.length; ci++) {
            if (rows[ci].length > maxCols) maxCols = rows[ci].length;
            if (rows[ci][2] && /^#[0-9a-fA-F]{3,8}$/.test(rows[ci][2])) {
                col3IsHex = true;
            }
        }
        var stripColCount = (!col3IsHex && maxCols >= 3) ? Math.min(maxCols - 2, 6) : 0;
        var stripDefs = [];
        for (var sc = 0; sc < stripColCount; sc++) {
            var colIdx = 2 + sc;
            stripDefs.push({
                colIdx: colIdx,
                name: (headerRow && headerRow[colIdx]) ? headerRow[colIdx] : ('Attr ' + (sc + 1)),
                values: {},
                colorMap: {},
                colorCursor: (sc * 3 + 2) % METADATA_PALETTE.length,
                legend: []
            });
        }

        var groupColors = {};
        var colorIdx = 0;
        var matched = 0;
        this.tipAnnotations = {};

        for (var r = startIdx; r < rows.length; r++) {
            var rawTaxon = rows[r][0];
            var grp = rows[r][1];
            var explicitColor = (col3IsHex && rows[r][2] && /^#[0-9a-fA-F]{3,8}$/.test(rows[r][2])) ? rows[r][2] : null;
            var resolved = tipMap[rawTaxon] || tipMap[rawTaxon.toLowerCase()];
            if (!resolved) continue;
            if (!groupColors[grp]) {
                groupColors[grp] = explicitColor || METADATA_PALETTE[colorIdx % METADATA_PALETTE.length];
                colorIdx++;
            }
            this.tipAnnotations[resolved] = {color: explicitColor || groupColors[grp], group: grp};
            for (var sd = 0; sd < stripDefs.length; sd++) {
                var def = stripDefs[sd];
                var val = rows[r][def.colIdx];
                if (!val) continue;
                if (!def.colorMap[val]) {
                    var c = /^#[0-9a-fA-F]{3,8}$/.test(val)
                        ? val
                        : METADATA_PALETTE[def.colorCursor % METADATA_PALETTE.length];
                    def.colorMap[val] = c;
                    def.colorCursor++;
                    def.legend.push({label: val, color: c});
                }
                def.values[resolved] = {label: val, color: def.colorMap[val]};
            }
            matched++;
        }

        this.metadataStrips = stripDefs
            .filter(function (d) { return d.legend.length > 0; })
            .map(function (d) { return {name: d.name, values: d.values, legend: d.legend}; });

        this._rebuildLegendItems();
        if (this.display) {
            this.display.layout();
            this._drawMetadataStrips();
            this._drawLegend();
        }
        this._notifyTreeChange();
        if (matched === 0) {
            this._setAnnotateStatus('No taxon names matched the tree tips.', true);
        } else {
            var stripMsg = this.metadataStrips.length
                ? (' + ' + this.metadataStrips.length + ' metadata strip' + (this.metadataStrips.length === 1 ? '' : 's'))
                : '';
            this._setAnnotateStatus(
                'Matched ' + matched + '/' + totalTips + ' tips across ' + this.legendItems.length + ' group' +
                (this.legendItems.length === 1 ? '' : 's') + stripMsg + '.',
                false
            );
        }
        return matched;
    };

    NGPTreeViewer.prototype.clearAnnotations = function () {
        this.tipAnnotations = {};
        this.legendItems = [];
        this.metadataStrips = [];
        this.legendTitle = 'Groups';
        if (this.display) {
            this.display.layout();
            this._drawMetadataStrips();
            this._drawLegend();
        }
        this._notifyTreeChange();
        this._setAnnotateStatus('Annotations cleared.', false);
    };

    NGPTreeViewer.prototype.collapseLowSupport = function (cutoff, $button) {
        if (!this.display || !this.display.phylotree) {
            return 0;
        }
        var threshold = (cutoff !== undefined && cutoff !== null)
            ? cutoff
            : (this.supportThreshold > 0 ? this.supportThreshold : 70);
        var phylo = this.display.phylotree;
        var toCollapse = [];
        phylo.nodes.each(function (n) {
            if (!n || !n.parent || phylo.isLeafNode(n) || n.collapsed) {
                return;
            }
            if (!n.data || !n.data.name) {
                return;
            }
            var parsed = parseSupportValue(n.data.name, this.supportPercentScale);
            if (parsed && parsed.pct < threshold) {
                toCollapse.push(n);
            }
        }.bind(this));
        // Collapse deepest nodes first so ancestors still find their children cleanly.
        toCollapse.sort(function (a, b) { return b.depth - a.depth; });
        var count = 0;
        for (var i = 0; i < toCollapse.length; i++) {
            try {
                if (!toCollapse[i].collapsed) {
                    this.display.toggleCollapse(toCollapse[i]);
                    count++;
                }
            } catch (e) {
                // Skip if already collapsed via ancestor
            }
        }
        if (count > 0) {
            this.display.update();
            this._drawMetadataStrips();
            this._drawLegend();
            this._setAnnotateStatus('Collapsed ' + count + ' clade' + (count === 1 ? '' : 's') + ' with support <' + threshold + '%.', false);
            if ($button && $button.length) {
                flashButtonText($button, 'Collapsed ' + count);
            }
        } else {
            this._setAnnotateStatus('No uncollapsed internal nodes with support <' + threshold + '%.', false);
        }
        return count;
    };

    NGPTreeViewer.prototype.expandAllClades = function () {
        if (!this.display || !this.display.phylotree) {
            return 0;
        }
        var count = 0;
        var collapsed = [];
        this.display.phylotree.nodes.each(function (n) {
            if (n && n.collapsed) {
                collapsed.push(n);
            }
        });
        // Expand shallowest first so nested collapsed clades become visible too.
        collapsed.sort(function (a, b) { return a.depth - b.depth; });
        for (var i = 0; i < collapsed.length; i++) {
            try {
                if (collapsed[i].collapsed) {
                    this.display.toggleCollapse(collapsed[i]);
                    count++;
                }
            } catch (e) {}
        }
        if (count > 0) {
            this.display.update();
            this._drawMetadataStrips();
            this._drawLegend();
            this._setAnnotateStatus('Expanded ' + count + ' clade' + (count === 1 ? '' : 's') + '.', false);
        } else {
            this._setAnnotateStatus('No collapsed clades to expand.', false);
        }
        return count;
    };

    NGPTreeViewer.prototype.getOrderedTipNames = function () {
        if (!this.display || !this.display.phylotree) {
            return [];
        }
        var tips = this.display.phylotree.getTips();
        var ordered = tips.slice().sort(function (a, b) {
            return (a.x || 0) - (b.x || 0);
        });
        var names = [];
        for (var i = 0; i < ordered.length; i++) {
            if (ordered[i].data && ordered[i].data.name) {
                names.push(ordered[i].data.name);
            }
        }
        return names;
    };

    NGPTreeViewer.prototype._setAnnotateStatus = function (msg, isError) {
        if (!this.$toolbar) return;
        this.$toolbar.find('[data-tv-role="annotate-status"]')
            .text(msg || '')
            .toggleClass('text-danger', !!isError)
            .toggleClass('text-muted', !isError);
    };

    NGPTreeViewer.prototype.hasRenderedSvg = function () {
        return $(this.container).find('svg').length > 0;
    };

    NGPTreeViewer.prototype.setLayout = function (mode) {
        this.options['is-radial'] = (mode === 'circular');
        this.options['is-unrooted'] = (mode === 'unrooted');
        if (this.$toolbar) {
            this.$toolbar.find('[data-tv-action="layout"]').removeClass('active');
            this.$toolbar.find('[data-tv-action="layout"][data-tv-value="' + mode + '"]').addClass('active');
        }
        return this.rebuild();
    };

    NGPTreeViewer.prototype.setCladogram = function (enabled) {
        this.isCladogram = !!enabled;
        this._syncToggleControl('cladogram', this.isCladogram);
        return this.rebuild();
    };

    NGPTreeViewer.prototype.setAlignTips = function (enabled) {
        this.options['align-tips'] = !!enabled;
        this._syncToggleControl('align-tips', this.options['align-tips']);
        return this.rebuild();
    };

    NGPTreeViewer.prototype.setSupportValues = function (enabled) {
        this.options['internal-names'] = !!enabled;
        this._syncToggleControl('support-values', this.options['internal-names']);
        if (this.$toolbar) {
            this.$toolbar.find('[data-tv-action="support-threshold"]').toggle(this.options['internal-names']);
            this.$toolbar.find('[data-tv-action="support-style"]').toggle(this.options['internal-names']);
        }
        return this.rebuild();
    };

    NGPTreeViewer.prototype.setSupportStyle = function (style) {
        this.supportStyle = (style === 'dots') ? 'dots' : 'numbers';
        if (this.$toolbar) {
            this.$toolbar.find('[data-tv-action="support-style"]').val(this.supportStyle);
        }
        if (this.options['internal-names']) {
            return this.rebuild();
        }
        return this.display;
    };

    NGPTreeViewer.prototype.serializeViewState = function () {
        var mode = this.options['is-radial'] ? 'circular' : (this.options['is-unrooted'] ? 'unrooted' : 'linear');
        var state = {
            l: mode,
            c: this.isCladogram ? 1 : 0,
            a: this.options['align-tips'] ? 1 : 0,
            s: this.options['internal-names'] ? 1 : 0,
            ss: this.supportStyle,
            st: this.supportThreshold,
            bl: this.showBranchLengths ? 1 : 0,
            fs: this.options['font-size'],
            ld: this.ladderizeDir || ''
        };
        if (Object.keys(this.tipAnnotations).length) {
            state.ann = this.tipAnnotations;
            state.lt = this.legendTitle;
        }
        if (this.metadataStrips && this.metadataStrips.length) {
            state.ms = this.metadataStrips;
        }
        return state;
    };

    NGPTreeViewer.prototype.shareViewState = function ($button) {
        try {
            var json = JSON.stringify(this.serializeViewState());
            var encoded = btoa(unescape(encodeURIComponent(json)))
                .replace(/\+/g, '-').replace(/\//g, '_').replace(/=+$/, '');
            var baseUrl = window.location.href.split('#')[0];
            var shareUrl = baseUrl + '#tv=' + encoded;
            if (window.history && typeof window.history.replaceState === 'function') {
                window.history.replaceState(null, '', '#tv=' + encoded);
            }
            return copyTextToClipboard(shareUrl).then(function () {
                flashButtonText($button, 'Link copied!');
                return shareUrl;
            });
        } catch (e) {
            flashButtonText($button, 'Error');
            return $.Deferred().reject(e).promise();
        }
    };

    NGPTreeViewer.prototype._applyStateFromUrlHash = function () {
        var hash = window.location.hash || '';
        if (hash.indexOf('#tv=') !== 0) {
            return false;
        }
        try {
            var b64 = hash.slice(4).replace(/-/g, '+').replace(/_/g, '/');
            while (b64.length % 4) b64 += '=';
            var json = decodeURIComponent(escape(atob(b64)));
            var state = JSON.parse(json);
            if (!state || typeof state !== 'object') return false;

            if (state.l === 'circular' || state.l === 'unrooted' || state.l === 'linear') {
                this.options['is-radial'] = (state.l === 'circular');
                this.options['is-unrooted'] = (state.l === 'unrooted');
                if (this.$toolbar) {
                    this.$toolbar.find('[data-tv-action="layout"]').removeClass('active');
                    this.$toolbar.find('[data-tv-action="layout"][data-tv-value="' + state.l + '"]').addClass('active');
                }
            }
            if (state.c !== undefined) {
                this.isCladogram = !!state.c;
                this._syncToggleControl('cladogram', this.isCladogram);
            }
            if (state.a !== undefined) {
                this.options['align-tips'] = !!state.a;
                this._syncToggleControl('align-tips', this.options['align-tips']);
            }
            if (state.s !== undefined) {
                this.options['internal-names'] = !!state.s;
                this._syncToggleControl('support-values', this.options['internal-names']);
                if (this.$toolbar) {
                    this.$toolbar.find('[data-tv-action="support-threshold"]').toggle(this.options['internal-names']);
                    this.$toolbar.find('[data-tv-action="support-style"]').toggle(this.options['internal-names']);
                }
            }
            if (state.ss === 'dots' || state.ss === 'numbers') {
                this.supportStyle = state.ss;
                if (this.$toolbar) {
                    this.$toolbar.find('[data-tv-action="support-style"]').val(this.supportStyle);
                }
            }
            if (typeof state.st === 'number') {
                this.supportThreshold = state.st;
                if (this.$toolbar) {
                    this.$toolbar.find('[data-tv-action="support-threshold"]').val(String(state.st));
                }
            }
            if (state.bl !== undefined) {
                this.showBranchLengths = !!state.bl;
                this._syncToggleControl('branch-lengths', this.showBranchLengths);
            }
            if (typeof state.fs === 'number' && state.fs >= 6 && state.fs <= 40) {
                this.options['font-size'] = state.fs;
            }
            if (state.ld === 'asc' || state.ld === 'desc') {
                this.ladderizeDir = state.ld;
                try {
                    var t = new window.phylotree.phylotree(this.newick);
                    ladderizeHierarchy(t.nodes, state.ld);
                    this.newick = sanitizeNewick(t.getNewick());
                } catch (e) {}
            }
            if (state.ann && typeof state.ann === 'object' && !Array.isArray(state.ann)) {
                var safeColorRe = /^(#[0-9a-fA-F]{3,8}|rgb\(\s*\d{1,3}\s*,\s*\d{1,3}\s*,\s*\d{1,3}\s*\)|rgba\(\s*\d{1,3}\s*,\s*\d{1,3}\s*,\s*\d{1,3}\s*,\s*(?:0|1|0?\.\d+)\s*\))$/;
                var isSafeKey = function (k) {
                    return typeof k === 'string' && k.length > 0 && k.length <= 256
                        && k !== '__proto__' && k !== 'constructor' && k !== 'prototype';
                };
                var safeAnn = Object.create(null);
                var annKeys = Object.keys(state.ann);
                var maxAnn = Math.min(annKeys.length, 2000);
                for (var ai = 0; ai < maxAnn; ai++) {
                    var ak = annKeys[ai];
                    if (!isSafeKey(ak)) continue;
                    var av = state.ann[ak];
                    if (!av || typeof av !== 'object') continue;
                    var aColor = typeof av.color === 'string' ? av.color.trim() : '';
                    if (!safeColorRe.test(aColor)) continue;
                    var aGroup = typeof av.group === 'string' ? av.group.slice(0, 120) : '';
                    safeAnn[ak] = { color: aColor, group: aGroup };
                }
                this.tipAnnotations = safeAnn;
                this.legendTitle = (typeof state.lt === 'string' && state.lt.trim())
                    ? state.lt.trim().slice(0, 120) : 'Groups';
                this._rebuildLegendItems();
            }
            if (Array.isArray(state.ms)) {
                var stripColorRe = /^(#[0-9a-fA-F]{3,8}|rgb\(\s*\d{1,3}\s*,\s*\d{1,3}\s*,\s*\d{1,3}\s*\)|rgba\(\s*\d{1,3}\s*,\s*\d{1,3}\s*,\s*\d{1,3}\s*,\s*(?:0|1|0?\.\d+)\s*\))$/;
                var isSafeStripKey = function (k) {
                    return typeof k === 'string' && k.length > 0 && k.length <= 256
                        && k !== '__proto__' && k !== 'constructor' && k !== 'prototype';
                };
                var safeStrips = [];
                var maxStrips = Math.min(state.ms.length, 20);
                for (var si = 0; si < maxStrips; si++) {
                    var rawStrip = state.ms[si];
                    if (!rawStrip || typeof rawStrip !== 'object') continue;
                    var sName = typeof rawStrip.name === 'string'
                        ? rawStrip.name.slice(0, 120) : ('Attr ' + (si + 1));
                    var sVals = Object.create(null);
                    if (rawStrip.values && typeof rawStrip.values === 'object' && !Array.isArray(rawStrip.values)) {
                        var vKeys = Object.keys(rawStrip.values);
                        var maxVals = Math.min(vKeys.length, 2000);
                        for (var vi = 0; vi < maxVals; vi++) {
                            var vk = vKeys[vi];
                            if (!isSafeStripKey(vk)) continue;
                            var vv = rawStrip.values[vk];
                            if (!vv || typeof vv !== 'object') continue;
                            var vc = typeof vv.color === 'string' ? vv.color.trim() : '';
                            if (!stripColorRe.test(vc)) continue;
                            var vl = typeof vv.label === 'string' ? vv.label.slice(0, 120) : '';
                            sVals[vk] = { label: vl, color: vc };
                        }
                    }
                    var sLegend = [];
                    if (Array.isArray(rawStrip.legend)) {
                        var maxLeg = Math.min(rawStrip.legend.length, 50);
                        for (var li = 0; li < maxLeg; li++) {
                            var lv = rawStrip.legend[li];
                            if (!lv || typeof lv !== 'object') continue;
                            var lc = typeof lv.color === 'string' ? lv.color.trim() : '';
                            if (!stripColorRe.test(lc)) continue;
                            var ll = typeof lv.label === 'string' ? lv.label.slice(0, 120) : '';
                            sLegend.push({ label: ll, color: lc });
                        }
                    }
                    safeStrips.push({ name: sName, values: sVals, legend: sLegend });
                }
                this.metadataStrips = safeStrips;
            }
            return true;
        } catch (e) {
            return false;
        }
    };

    NGPTreeViewer.prototype.setSupportThreshold = function (pct) {
        var val = parseInt(pct, 10);
        this.supportThreshold = isNaN(val) ? 0 : val;
        if (this.$toolbar) {
            this.$toolbar.find('[data-tv-action="support-threshold"]').val(String(this.supportThreshold));
        }
        if (this.options['internal-names']) {
            return this.rebuild();
        }
        return this.display;
    };

    NGPTreeViewer.prototype.setBranchLengths = function (enabled) {
        this.showBranchLengths = !!enabled;
        this._syncToggleControl('branch-lengths', this.showBranchLengths);
        // Uses layout(), never phylotree 2.6.0's buggy refresh(), to preserve pan/zoom.
        if (this.display) {
            this.display.layout();
        }
        return this;
    };

    NGPTreeViewer.prototype.midpointReroot = function ($button) {
        if (!this.display || !this.display.phylotree) {
            return null;
        }
        // Use real branch lengths (this.newick when cladogram overrides branch lengths).
        var currentNwk = (!this.isCladogram)
            ? sanitizeNewick(this.display.phylotree.getNewick())
            : this.newick;
        var tree = new window.phylotree.phylotree(currentNwk);
        var mid = computeExactMidpoint(tree);
        if (!mid || !mid.node) {
            flashButtonText($button, 'No branch lengths');
            return null;
        }
        try {
            tree.reroot(mid.node, mid.fraction);
            this.newick = sanitizeNewick(tree.getNewick());
            this.rebuild();
            flashButtonText($button, 'Rerooted!');
        } catch (e) {
            flashButtonText($button, 'Cannot reroot');
        }
        return this.display;
    };

    NGPTreeViewer.prototype.ladderize = function (direction, $button) {
        if (!this.display || !this.display.phylotree) {
            return null;
        }
        var nextDir = direction || (this.ladderizeDir === 'asc' ? 'desc' : 'asc');
        this.ladderizeDir = nextDir;
        var currentNwk = (!this.isCladogram)
            ? sanitizeNewick(this.display.phylotree.getNewick())
            : this.newick;
        var tree = new window.phylotree.phylotree(currentNwk);
        ladderizeHierarchy(tree.nodes, nextDir);
        this.newick = sanitizeNewick(tree.getNewick());
        this.rebuild();
        if ($button && $button.length) {
            $button.attr('title', nextDir === 'asc'
                ? 'Ladderized ascending (click for descending)'
                : 'Ladderized descending (click for ascending)');
            $button.toggleClass('active', true);
        }
        return this.display;
    };

    NGPTreeViewer.prototype.setSearchQuery = function (query) {
        this.searchQuery = String(query || '');
        this._searchMatcher = buildSearchMatcher(this.searchQuery);
        this._updateSearchState();
        if (this.display) {
            // Re-run node styler via layout() (fast, keeps current zoom/pan).
            this.display.layout();
        }
        return this;
    };

    NGPTreeViewer.prototype.selectSearchMatches = function ($button) {
        if (!this.display || !this._searchMatcher) {
            return [];
        }
        var matcher = this._searchMatcher;
        var display = this.display;
        display.modifySelection(function (edge) {
            var target = edge && edge.target;
            return !!(target && display.phylotree.isLeafNode(target) && matcher(target.data && target.data.name));
        }, undefined, undefined, false, 'true');
        var names = this.getSelectedTipNames();
        if ($button && $button.length) {
            flashButtonText($button, 'Selected ' + names.length);
        }
        return names;
    };

    NGPTreeViewer.prototype.zoomIn = function () {
        if (this.display && this.display.zoomBehavior) {
            this.display.zoomBehavior.scaleBy(this.display.svg, 1.3);
        }
        return this;
    };

    NGPTreeViewer.prototype.zoomOut = function () {
        if (this.display && this.display.zoomBehavior) {
            this.display.zoomBehavior.scaleBy(this.display.svg, 1 / 1.3);
        }
        return this;
    };

    NGPTreeViewer.prototype.resetView = function () {
        if (this.originalNewick) {
            this.newick = this.originalNewick;
        }
        this.ladderizeDir = null;
        this._userAdjustedWidth = false;
        this._userAdjustedHeight = false;
        this.options.width = this.defaultWidth;
        this.options.height = this.autoFitHeight
            ? this._computeAutoFitHeight(this.tipCount)
            : this.defaultHeight;
        this.options['font-size'] = this.defaultFontSize;
        if (this.$toolbar) {
            this.$toolbar.find('[data-tv-action="ladderize"]').removeClass('active');
        }
        return this.rebuild();
    };

    NGPTreeViewer.prototype.setFontSize = function (px) {
        var val = parseInt(px, 10);
        if (!isNaN(val)) {
            this.options['font-size'] = val;
            this.rebuild();
        }
        return this;
    };

    NGPTreeViewer.prototype.setWidth = function (px) {
        var val = parseInt(px, 10);
        if (!isNaN(val)) {
            this._userAdjustedWidth = true;
            this.options.width = val;
            this.rebuild();
        }
        return this;
    };

    NGPTreeViewer.prototype.setHeight = function (px) {
        var val = parseInt(px, 10);
        if (!isNaN(val)) {
            this._userAdjustedHeight = true;
            this.options.height = val;
            this.rebuild();
        }
        return this;
    };

    NGPTreeViewer.prototype.toggleFullscreen = function ($button) {
        var $target = this.fullscreenTarget
            ? $(this.fullscreenTarget)
            : $(this.container).closest('.card, .tree-viewer-wrapper');
        if (!$target.length) {
            $target = $(this.container);
        }
        var active = !$target.hasClass('tree-viewer-fullscreen');
        $target.toggleClass('tree-viewer-fullscreen', active);
        $('body').toggleClass('tree-viewer-fullscreen-open', active);
        if ($button && $button.length) {
            $button.toggleClass('active', active);
            $button.find('i')
                .toggleClass('bi-arrows-fullscreen', !active)
                .toggleClass('bi-fullscreen-exit', active);
            $button.attr('title', active ? 'Exit fullscreen (Esc)' : 'Toggle fullscreen');
        }
        var self = this;
        setTimeout(function () { self._repositionLegend(); }, 0);
        return active;
    };

    NGPTreeViewer.prototype.clearSelection = function ($button) {
        if (!this.display) {
            return this;
        }
        var attr = this.display.selection_attribute_name || 'selected';
        this.display.modifySelection(function () { return false; }, attr, undefined, false, 'false');
        if (this.display.phylotree && this.display.phylotree.nodes) {
            this.display.phylotree.nodes.each(function (n) {
                if (n && n[attr]) {
                    n[attr] = false;
                }
            });
        }
        this.display.layout();
        // Also close any open node context menu.
        var containerEl = $(this.container)[0];
        if (containerEl) {
            var menuEl = containerEl.querySelector('#d3_layout_phylotree_context_menu');
            if (menuEl) {
                menuEl.style.display = 'none';
            }
        }
        if ($button && $button.length) {
            flashButtonText($button, this.compactCopyFeedback ? '✓' : 'Cleared');
        }
        return this;
    };

    NGPTreeViewer.prototype.getSelectedTipNames = function () {
        if (!this.display) {
            return [];
        }
        var display = this.display;
        var selected = display.getSelection();
        var names = [];
        selected.forEach(function (node) {
            if (display.phylotree.isLeafNode(node)) {
                names.push(node.data.name);
            } else {
                display.phylotree.selectAllDescendants(node, true, false)
                    .forEach(function (leaf) { names.push(leaf.data.name); });
            }
        });
        return names.filter(function (name, i) { return names.indexOf(name) === i; });
    };

    NGPTreeViewer.prototype.copySelectedTipNames = function ($button) {
        var names = this.getSelectedTipNames();
        if (names.length === 0) {
            flashButtonText($button, this.compactCopyFeedback ? 'None selected' : 'Nothing selected');
            return $.Deferred().resolve(names).promise();
        }
        var compact = this.compactCopyFeedback;
        return copyTextToClipboard(names.join('\n')).then(function () {
            var msg = compact
                ? ('+' + names.length + '!')
                : ('Copied ' + names.length + ' name' + (names.length === 1 ? '' : 's') + '!');
            flashButtonText($button, msg);
            return names;
        });
    };

    NGPTreeViewer.prototype.exportNewick = function (filename) {
        // When in cladogram mode, this.display.phylotree has synthetic unit branch lengths;
        // export this.newick (which holds the real branch lengths + any reroot/ladderize).
        var nwk = (!this.isCladogram && this.display && this.display.phylotree)
            ? this.display.phylotree.getNewick()
            : this.newick;
        if (!nwk) {
            return;
        }
        var outName = filename || (this.exportFilename + '.nwk');
        downloadBlob(new Blob([nwk + '\n'], {type: 'text/plain;charset=utf-8'}), outName);
    };

    NGPTreeViewer.prototype._getExportCss = function (callback) {
        var url = this.cssUrl;
        if (Object.prototype.hasOwnProperty.call(cssCacheByUrl, url)) {
            callback(cssCacheByUrl[url]);
            return;
        }
        $.get(url, function (css) {
            cssCacheByUrl[url] = css;
            callback(css);
        }).fail(function () {
            cssCacheByUrl[url] = '';
            callback('');
        });
    };

    NGPTreeViewer.prototype._buildExportableSvg = function (css) {
        var liveSvg = this.display.svg.node();
        var clone = liveSvg.cloneNode(true);
        var width = this.options.width;
        var height = this.options.height;
        try {
            var containerG = liveSvg.querySelector('.phylotree-container');
            if (containerG && typeof containerG.getBBox === 'function') {
                var bbox = containerG.getBBox();
                width = Math.max(width, Math.ceil(bbox.x + bbox.width + 40));
                height = Math.max(height, Math.ceil(bbox.y + bbox.height + 40));
            }
        } catch (e) {
            // Fall back to configured width/height if getBBox is unavailable.
        }
        clone.removeAttribute('style');
        clone.setAttribute('xmlns', 'http://www.w3.org/2000/svg');
        clone.setAttribute('width', width);
        clone.setAttribute('height', height);
        if (!clone.getAttribute('viewBox')) {
            clone.setAttribute('viewBox', '0 0 ' + width + ' ' + height);
        }
        // Position the legend in the top-right corner of the full exported SVG canvas.
        var clonedLegend = clone.querySelector('.tv-legend');
        if (clonedLegend) {
            var legendW = parseFloat(clonedLegend.getAttribute('data-tv-legend-w')) || 140;
            clonedLegend.setAttribute('transform', 'translate(' + Math.max(10, width - legendW - 12) + ', 10)');
        }
        var extraCss = [
            '.branch-length-label { font-size: 9px; fill: #888; }',
            '.tv-scale-bg { fill: rgba(255, 255, 255, 0.9); stroke: #cbd5e1; stroke-width: 1; }',
            '.tv-scale-line { stroke: #2c3e50; stroke-width: 1.6; stroke-linecap: round; }',
            '.tv-scale-label { font-size: 11px; font-weight: 600; fill: #2c3e50; font-family: system-ui, -apple-system, sans-serif; }',
            '.tv-support-high { fill: #217362; font-weight: 600; }',
            '.tv-support-mid { fill: #b86d1f; font-weight: 600; }',
            '.tv-support-low { fill: #8b97a8; }',
            '.internal-node circle.tv-support-dot-high, .tv-support-dot-high { fill: #217362 !important; stroke: #ffffff !important; stroke-width: 1.4 !important; }',
            '.internal-node circle.tv-support-dot-mid, .tv-support-dot-mid { fill: #d98a3c !important; stroke: #ffffff !important; stroke-width: 1.4 !important; }',
            '.internal-node circle.tv-support-dot-low, .tv-support-dot-low { fill: #ffffff !important; stroke: #64748b !important; stroke-width: 1.6 !important; }',
            '.tv-strip-header { font-size: 9.5px; font-weight: 700; fill: #475569; font-family: system-ui, -apple-system, sans-serif; }',
            '.tv-strip-cell { stroke: #ffffff; stroke-width: 0.8; }',
            '.tv-search-match { fill: #b85d00 !important; font-weight: 700 !important; }',
            '.tv-search-dim { opacity: 0.35; }',
            '.tv-legend-bg { fill: rgba(255, 255, 255, 0.92); stroke: #cbd5e1; stroke-width: 1; }',
            '.tv-legend-title { font-size: 10.5px; font-weight: 700; fill: #475569; font-family: system-ui, -apple-system, sans-serif; }',
            '.tv-legend-text { font-size: 11px; fill: #2c3e50; font-family: system-ui, -apple-system, sans-serif; }'
        ].join('\n');
        var styleEl = document.createElementNS('http://www.w3.org/2000/svg', 'style');
        styleEl.textContent = css + '\n' + extraCss + '\n';
        clone.insertBefore(styleEl, clone.firstChild);
        return clone;
    };

    NGPTreeViewer.prototype.exportSvg = function (filename) {
        if (!this.display) {
            return;
        }
        var self = this;
        var outName = filename || (this.exportFilename + '.svg');
        this._getExportCss(function (css) {
            var svgString = new XMLSerializer().serializeToString(self._buildExportableSvg(css));
            downloadBlob(new Blob([svgString], {type: 'image/svg+xml'}), outName);
        });
    };

    NGPTreeViewer.prototype.exportPng = function (filename) {
        if (!this.display) {
            return;
        }
        var self = this;
        var outName = filename || (this.exportFilename + '.png');
        this._getExportCss(function (css) {
            var svgEl = self._buildExportableSvg(css);
            var exportW = parseFloat(svgEl.getAttribute('width')) || self.options.width;
            var exportH = parseFloat(svgEl.getAttribute('height')) || self.options.height;
            var svgString = new XMLSerializer().serializeToString(svgEl);
            // Base64 data URI avoids tainted-canvas errors on canvas.toBlob().
            var dataUrl = 'data:image/svg+xml;base64,' +
                btoa(unescape(encodeURIComponent(svgString)));
            var img = new Image();
            img.onload = function () {
                var scale = 2;
                var canvas = document.createElement('canvas');
                canvas.width = exportW * scale;
                canvas.height = exportH * scale;
                var ctx = canvas.getContext('2d');
                ctx.fillStyle = '#fff';
                ctx.fillRect(0, 0, canvas.width, canvas.height);
                ctx.scale(scale, scale);
                ctx.drawImage(img, 0, 0, exportW, exportH);
                canvas.toBlob(function (blob) {
                    downloadBlob(blob, outName);
                }, 'image/png');
            };
            img.src = dataUrl;
        });
    };

    NGPTreeViewer.prototype._syncToggleControl = function (action, enabled) {
        if (!this.$toolbar) {
            return;
        }
        this.$toolbar.find('[data-tv-action="' + action + '"]').each(function () {
            var $el = $(this);
            if ($el.is(':checkbox')) {
                $el.prop('checked', !!enabled);
            } else {
                $el.toggleClass('active', !!enabled).attr('aria-pressed', enabled ? 'true' : 'false');
            }
        });
    };

    NGPTreeViewer.prototype.bindToolbar = function (toolbarSelectorOrEl) {
        var $tb = $(toolbarSelectorOrEl);
        if (!$tb.length) {
            return this;
        }
        this.$toolbar = $tb;
        var self = this;

        $tb.off('.ngptv');

        $tb.on('click.ngptv', '[data-tv-action="layout"]', function () {
            self.setLayout($(this).data('tv-value') || 'linear');
        });

        function bindToggle(action, getter, setter) {
            $tb.on('change.ngptv', 'input[type="checkbox"][data-tv-action="' + action + '"]', function () {
                setter.call(self, this.checked);
            });
            $tb.on('click.ngptv', 'button[data-tv-action="' + action + '"]', function () {
                setter.call(self, !getter.call(self));
            });
        }

        bindToggle('cladogram', function () { return this.isCladogram; }, this.setCladogram);
        bindToggle('align-tips', function () { return this.options['align-tips']; }, this.setAlignTips);
        bindToggle('support-values', function () { return this.options['internal-names']; }, this.setSupportValues);
        bindToggle('branch-lengths', function () { return this.showBranchLengths; }, this.setBranchLengths);

        $tb.on('change.ngptv', '[data-tv-action="support-threshold"]', function () {
            self.setSupportThreshold(this.value);
        });
        $tb.on('change.ngptv', '[data-tv-action="support-style"]', function () {
            self.setSupportStyle(this.value);
        });

        $tb.on('click.ngptv', '[data-tv-action="midpoint"]', function () {
            self.midpointReroot($(this));
        });
        $tb.on('click.ngptv', '[data-tv-action="ladderize"]', function () {
            self.ladderize(null, $(this));
        });

        $tb.on('input.ngptv', '[data-tv-action="search"]', function () {
            self.setSearchQuery(this.value);
        });
        $tb.on('click.ngptv', '[data-tv-action="select-matches"]', function () {
            self.selectSearchMatches($(this));
        });

        $tb.on('click.ngptv', '[data-tv-action="zoom-in"]', function () { self.zoomIn(); });
        $tb.on('click.ngptv', '[data-tv-action="zoom-out"]', function () { self.zoomOut(); });
        $tb.on('click.ngptv', '[data-tv-action="zoom-reset"]', function () { self.resetView(); });

        $tb.on('input.ngptv', '[data-tv-action="font-size"]', function () { self.setFontSize(this.value); });
        $tb.on('input.ngptv', '[data-tv-action="width"]', function () { self.setWidth(this.value); });
        $tb.on('input.ngptv', '[data-tv-action="height"]', function () { self.setHeight(this.value); });

        $tb.on('click.ngptv', '[data-tv-action="fullscreen"]', function () {
            self.toggleFullscreen($(this));
        });

        $tb.on('click.ngptv', '[data-tv-action="clear-selection"]', function () {
            self.clearSelection($(this));
        });
        $tb.on('click.ngptv', '[data-tv-action="copy-tips"]', function () {
            self.copySelectedTipNames($(this));
        });
        $tb.on('click.ngptv', '[data-tv-action="share-view"]', function () {
            self.shareViewState($(this));
        });
        $tb.on('click.ngptv', '[data-tv-action="export-svg"]', function () { self.exportSvg(); });
        $tb.on('click.ngptv', '[data-tv-action="export-png"]', function () { self.exportPng(); });
        $tb.on('click.ngptv', '[data-tv-action="export-nwk"]', function () { self.exportNewick(); });

        // Annotate / Metadata drawer controls
        $tb.on('click.ngptv', '[data-tv-action="toggle-annotate"]', function () {
            var $drawer = $tb.find('[data-tv-role="annotate-drawer"]');
            var open = $drawer.is(':hidden');
            $drawer.toggle(open);
            $(this).toggleClass('active', open).attr('aria-pressed', open ? 'true' : 'false');
        });
        $tb.on('click.ngptv', '[data-tv-swatch]', function () {
            $tb.find('[data-tv-swatch]').removeClass('active');
            $(this).addClass('active');
            self.activeColor = $(this).data('tv-swatch');
        });
        $tb.on('click.ngptv', '[data-tv-action="color-clade"]', function () {
            var label = $tb.find('[data-tv-role="clade-label"]').val();
            self.colorSelectedClade(self.activeColor, label);
        });
        $tb.on('click.ngptv', '[data-tv-action="reroot-selected"]', function () {
            self.rerootOnSelection($(this));
        });
        $tb.on('click.ngptv', '[data-tv-action="collapse-low-support"]', function () {
            self.collapseLowSupport(undefined, $(this));
        });
        $tb.on('click.ngptv', '[data-tv-action="expand-all"]', function () {
            self.expandAllClades();
        });
        $tb.on('click.ngptv', '[data-tv-action="clear-annotations"]', function () {
            self.clearAnnotations();
        });
        $tb.on('click.ngptv', '[data-tv-action="meta-apply"]', function () {
            var raw = $tb.find('[data-tv-role="meta-paste"]').val();
            self.applyMetadataTable(raw);
        });
        $tb.on('change.ngptv', '[data-tv-action="meta-file"]', function () {
            var f = this.files && this.files[0];
            if (!f) return;
            var reader = new FileReader();
            reader.onload = function (ev) {
                self.applyMetadataTable(String(ev.target.result || ''));
            };
            reader.readAsText(f);
            this.value = '';
        });

        // Allow drag-and-drop of a TSV/CSV metadata file directly onto the tree viewport
        var $viewport = $(this.container);
        $viewport.off('.ngptv-drop')
            .on('dragover.ngptv-drop', function (e) { e.preventDefault(); })
            .on('drop.ngptv-drop', function (e) {
                var files = e.originalEvent && e.originalEvent.dataTransfer && e.originalEvent.dataTransfer.files;
                if (!files || !files.length) return;
                e.preventDefault();
                var f = files[0];
                if (!/\.(tsv|csv|txt)$/i.test(f.name)) return;
                var reader = new FileReader();
                reader.onload = function (ev) {
                    $tb.find('[data-tv-role="annotate-drawer"]').show();
                    $tb.find('[data-tv-action="toggle-annotate"]').addClass('active').attr('aria-pressed', 'true');
                    self.applyMetadataTable(String(ev.target.result || ''));
                };
                reader.readAsText(f);
            });

        // Keep the in-SVG legend pinned to the visible top-right corner on window resize.
        $(window).off('resize.ngptv-' + this.container).on('resize.ngptv-' + this.container, function () {
            self._repositionLegend();
        });

        // Escape exits fullscreen cleanly.
        $(document).off('keydown.ngptv-' + this.container).on('keydown.ngptv-' + this.container, function (e) {
            if (e.key === 'Escape') {
                var $target = self.fullscreenTarget
                    ? $(self.fullscreenTarget)
                    : $(self.container).closest('.card, .tree-viewer-wrapper');
                if ($target.hasClass('tree-viewer-fullscreen')) {
                    self.toggleFullscreen($tb.find('[data-tv-action="fullscreen"]'));
                }
            }
        });

        this._syncSliderControls();
        this._updateSearchState();
        return this;
    };

    window.NGPTreeViewer = NGPTreeViewer;
})(window, document, window.jQuery);
