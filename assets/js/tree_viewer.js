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
        var original = $button.data('tv-original-text');
        if (original === undefined) {
            original = $button.text();
            $button.data('tv-original-text', original);
        }
        $button.text(text);
        clearTimeout($button.data('tv-flash-timer'));
        $button.data('tv-flash-timer', setTimeout(function () {
            $button.text($button.data('tv-original-text'));
        }, 1500));
    }

    function downloadBlob(blob, filename) {
        var url = URL.createObjectURL(blob);
        var $link = $('<a></a>').attr({href: url, download: filename}).appendTo('body');
        $link[0].click();
        $link.remove();
        setTimeout(function () { URL.revokeObjectURL(url); }, 1000);
    }

    function NGPTreeViewer(config) {
        config = config || {};

        // MUST stay a CSS selector string (never a DOM node): phylotree.js 2.6.0's
        // nodeDropdownMenu calls document.querySelector(container) directly.
        this.container = config.container || '#tree_container';
        this.cssUrl = config.cssUrl || '/static/phylotree-2.6.0/phylotree.css';
        this.compactCopyFeedback = !!config.compactCopyFeedback;
        this.exportFilename = config.exportFilename || 'tree';
        this.newick = '';
        this.display = null;
        this.showBranchLengths = !!config.showBranchLengths;
        this.$toolbar = null;

        var self = this;

        /**
         * Custom edge-styler drawing branch-length text labels as siblings inside
         * <g class="phylotree-container"> (never as invalid children of <path>).
         * Registered at render time via options['edge-styler'] so full rebuilds
         * preserve labels, and guarded against phylotree 2.6.0's broken refresh()
         * arrow-function bug during built-in node selection.
         */
        this._branchLengthStyler = function (element, edgeDatum) {
            var node = element && element.node && element.node();
            if (!node || typeof node.querySelectorAll !== 'function') {
                return;
            }
            var parent = this.svg.select('.' + this.css_classes['tree-container']);
            parent.selectAll('.branch-length-label')
                .filter(function (d) { return d === edgeDatum; })
                .remove();
            var length = this.phylotree.branch_length_accessor(edgeDatum.target);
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

        this.options = $.extend({
            container: this.container,
            width: config.width !== undefined ? config.width : 1200,
            height: config.height !== undefined ? config.height : 800,
            // responsive: false keeps width/height as independent literal SVG attributes
            // instead of an isotropic viewBox that cross-scales height & fonts when width changes.
            responsive: false,
            'show-scale': config.showScale !== undefined ? config.showScale : true,
            selectable: true,
            collapsible: true,
            reroot: true,
            hide: true,
            // brush: false avoids competing with zoom drag-to-pan on plain mouse drag.
            brush: false,
            zoom: config.zoom !== undefined ? config.zoom : true,
            'font-size': config.fontSize !== undefined ? config.fontSize : 14,
            'align-tips': false,
            'is-radial': false,
            'is-unrooted': false,
            'internal-names': false,
            // fit-to-size ties rendered extent to width/height and allows font-size to scale freely.
            'left-right-spacing': 'fit-to-size',
            'top-bottom-spacing': 'fit-to-size',
            'edge-styler': this._branchLengthStyler
        }, config.phylotreeOptions || {});

        if (typeof config.nodeStyler === 'function') {
            this.options['node-styler'] = config.nodeStyler;
        }

        if (config.toolbar) {
            this.bindToolbar(config.toolbar);
        }
    }

    NGPTreeViewer.sanitizeNewick = sanitizeNewick;

    NGPTreeViewer.prototype.setPendingNewick = function (rawNewick) {
        this.newick = sanitizeNewick(rawNewick);
        return this;
    };

    NGPTreeViewer.prototype.setNewick = function (rawNewick) {
        this.setPendingNewick(rawNewick);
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
        $container.empty();
        var tree = new window.phylotree.phylotree(this.newick);
        this.display = tree.render($.extend({}, this.options, {container: this.container}));
        $container.append(this.display.show());
        return this.display;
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

    NGPTreeViewer.prototype.setAlignTips = function (enabled) {
        this.options['align-tips'] = !!enabled;
        this._syncToggleControl('align-tips', this.options['align-tips']);
        return this.rebuild();
    };

    NGPTreeViewer.prototype.setSupportValues = function (enabled) {
        this.options['internal-names'] = !!enabled;
        this._syncToggleControl('support-values', this.options['internal-names']);
        return this.rebuild();
    };

    NGPTreeViewer.prototype.setBranchLengths = function (enabled) {
        this.showBranchLengths = !!enabled;
        this._syncToggleControl('branch-lengths', this.showBranchLengths);
        // Uses layout(), never phylotree 2.6.0's buggy refresh(), to preserve current pan/zoom.
        if (this.display) {
            this.display.layout();
        }
        return this;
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
            this.options.width = val;
            this.rebuild();
        }
        return this;
    };

    NGPTreeViewer.prototype.setHeight = function (px) {
        var val = parseInt(px, 10);
        if (!isNaN(val)) {
            this.options.height = val;
            this.rebuild();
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
            if ($button && $button.length) {
                flashButtonText($button, this.compactCopyFeedback ? 'None selected' : 'Nothing selected');
            }
            return $.Deferred().resolve(names).promise();
        }
        var compact = this.compactCopyFeedback;
        return copyTextToClipboard(names.join('\n')).then(function () {
            if ($button && $button.length) {
                var msg = compact
                    ? ('+' + names.length + '!')
                    : ('Copied ' + names.length + ' name' + (names.length === 1 ? '' : 's') + '!');
                flashButtonText($button, msg);
            }
            return names;
        });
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
        var clone = this.display.svg.node().cloneNode(true);
        var width = this.options.width;
        var height = this.options.height;
        clone.setAttribute('xmlns', 'http://www.w3.org/2000/svg');
        clone.setAttribute('width', width);
        clone.setAttribute('height', height);
        if (!clone.getAttribute('viewBox')) {
            clone.setAttribute('viewBox', '0 0 ' + width + ' ' + height);
        }
        var styleEl = document.createElementNS('http://www.w3.org/2000/svg', 'style');
        styleEl.textContent = css + '\n.branch-length-label { font-size: 9px; fill: #888; }\n';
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
            var svgString = new XMLSerializer().serializeToString(self._buildExportableSvg(css));
            // Base64 data URI avoids tainted-canvas errors on canvas.toBlob().
            var dataUrl = 'data:image/svg+xml;base64,' +
                btoa(unescape(encodeURIComponent(svgString)));
            var img = new Image();
            img.onload = function () {
                var scale = 2;
                var width = self.options.width;
                var height = self.options.height;
                var canvas = document.createElement('canvas');
                canvas.width = width * scale;
                canvas.height = height * scale;
                var ctx = canvas.getContext('2d');
                ctx.fillStyle = '#fff';
                ctx.fillRect(0, 0, canvas.width, canvas.height);
                ctx.scale(scale, scale);
                ctx.drawImage(img, 0, 0, width, height);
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

        bindToggle('align-tips', function () { return this.options['align-tips']; }, this.setAlignTips);
        bindToggle('support-values', function () { return this.options['internal-names']; }, this.setSupportValues);
        bindToggle('branch-lengths', function () { return this.showBranchLengths; }, this.setBranchLengths);

        $tb.on('click.ngptv', '[data-tv-action="zoom-in"]', function () { self.zoomIn(); });
        $tb.on('click.ngptv', '[data-tv-action="zoom-out"]', function () { self.zoomOut(); });
        $tb.on('click.ngptv', '[data-tv-action="zoom-reset"]', function () { self.resetView(); });

        $tb.on('input.ngptv', '[data-tv-action="font-size"]', function () { self.setFontSize(this.value); });
        $tb.on('input.ngptv', '[data-tv-action="width"]', function () { self.setWidth(this.value); });
        $tb.on('input.ngptv', '[data-tv-action="height"]', function () { self.setHeight(this.value); });

        $tb.on('click.ngptv', '[data-tv-action="copy-tips"]', function () {
            self.copySelectedTipNames($(this));
        });
        $tb.on('click.ngptv', '[data-tv-action="export-svg"]', function () { self.exportSvg(); });
        $tb.on('click.ngptv', '[data-tv-action="export-png"]', function () { self.exportPng(); });

        return this;
    };

    window.NGPTreeViewer = NGPTreeViewer;
})(window, document, window.jQuery);
