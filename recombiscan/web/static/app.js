/* RecombiScan local GUI. Vanilla JS: no build step, no dependency to install. */
(function () {
  "use strict";

  var env = null;
  var pollTimer = null;
  var logOffset = 0;

  // ----------------------------------------------------------- utilities

  function h(html) { var d = document.createElement("div"); d.innerHTML = html; return d; }
  function esc(s) {
    return String(s === undefined || s === null ? "" : s).replace(/[&<>"']/g, function (c) {
      return {"&": "&amp;", "<": "&lt;", ">": "&gt;", '"': "&quot;", "'": "&#39;"}[c];
    });
  }
  function el(id) { return document.getElementById(id); }
  function main() { return el("main"); }

  function api(path, options) {
    return fetch(path, options).then(function (r) {
      return r.json().then(function (data) {
        if (!r.ok) throw new Error(data.error || ("HTTP " + r.status));
        return data;
      });
    });
  }

  function fmtP(v) {
    if (v === "" || v === null || v === undefined) return "—";
    var n = Number(v);
    if (!isFinite(n)) return esc(v);
    return n === 0 ? "0" : n.toExponential(2);
  }
  function num(v) { return (v === "" || v === null || v === undefined) ? "—" : v; }
  function secs(s) { return s === null || s === undefined ? "" : s + "s"; }

  function fail(message) {
    main().innerHTML = '<div class="note err">' + esc(message) + "</div>";
  }

  // ------------------------------------------------------- figure saving

  function saveBlob(name, blob) {
    var url = URL.createObjectURL(blob);
    var a = document.createElement("a");
    a.href = url; a.download = name;
    document.body.appendChild(a); a.click(); document.body.removeChild(a);
    setTimeout(function () { URL.revokeObjectURL(url); }, 2000);
  }

  function savePngFromSvgUrl(url, name, button) {
    var label = button.textContent;
    button.textContent = "...";
    fetch(url).then(function (r) { return r.text(); }).then(function (text) {
      var box = /viewBox="([^"]+)"/.exec(text);
      var parts = box ? box[1].trim().split(/\s+/) : ["0", "0", "760", "400"];
      var w = parseFloat(parts[2]) || 760, hgt = parseFloat(parts[3]) || 400, scale = 2;
      var blobUrl = URL.createObjectURL(new Blob([text], {type: "image/svg+xml"}));
      var img = new Image();
      img.onload = function () {
        var canvas = document.createElement("canvas");
        canvas.width = Math.round(w * scale);
        canvas.height = Math.round(hgt * scale);
        var ctx = canvas.getContext("2d");
        ctx.fillStyle = "#ffffff";
        ctx.fillRect(0, 0, canvas.width, canvas.height);
        ctx.setTransform(scale, 0, 0, scale, 0, 0);
        ctx.drawImage(img, 0, 0);
        URL.revokeObjectURL(blobUrl);
        canvas.toBlob(function (blob) {
          button.textContent = label;
          if (blob) saveBlob(name + ".png", blob);
        }, "image/png");
      };
      img.onerror = function () {
        URL.revokeObjectURL(blobUrl);
        button.textContent = "SVG only";
      };
      img.src = blobUrl;
    }).catch(function () { button.textContent = "failed"; });
  }

  function figureBlock(runId, file, caption) {
    var url = "/api/runs/" + encodeURIComponent(runId) + "/figure/" +
      encodeURIComponent(file);
    var base = file.replace(/\.svg$/, "");
    var wrap = document.createElement("figure");
    wrap.className = "fig";
    wrap.innerHTML =
      '<div class="figbar"><span>' + esc(caption) + "</span><span></span></div>" +
      '<img alt="' + esc(caption) + '" src="' + url + '">';
    var bar = wrap.querySelector(".figbar span:last-child");
    var svgBtn = document.createElement("button");
    svgBtn.className = "small";
    svgBtn.textContent = "SVG";
    svgBtn.onclick = function () { window.location = url; };
    var pngBtn = document.createElement("button");
    pngBtn.className = "small";
    pngBtn.textContent = "PNG";
    pngBtn.onclick = function () { savePngFromSvgUrl(url, base, pngBtn); };
    bar.appendChild(svgBtn);
    bar.appendChild(pngBtn);
    return wrap;
  }

  // ------------------------------------------------------------- sidebar

  function paintSidebar(runs) {
    var list = el("recent");
    if (!runs.length) {
      list.innerHTML = '<li style="font-size:11px;color:#78716C">nothing yet</li>';
      return;
    }
    list.innerHTML = runs.slice(0, 6).map(function (r) {
      var target = r.status === "running" ? "#progress/" : "#results/";
      var sub = r.status === "done"
        ? (r.summary && r.summary.events !== undefined
            ? r.summary.events + " events" : "done")
        : r.status;
      return '<li><a href="' + target + encodeURIComponent(r.id) + '">' +
        '<div class="rid">' + esc(r.id) + "</div>" +
        '<div class="rsub">' + esc(r.input_name) + " · " + esc(sub) + "</div></a></li>";
    }).join("");
  }

  function paintEnv() {
    if (!env) return;
    var b = env.backends || {};
    var lines = ["trees: " + esc(env.resolved)];
    if (env.iqtree_version) lines.push("IQ-TREE " + esc(env.iqtree_version));
    else lines.push("IQ-TREE not installed");
    if (!b.fasttree) lines.push("FastTree not installed");
    el("env").innerHTML = lines.join("<br>");
    if (env.token) el("quit-wrap").hidden = false;
  }

  // The server keeps running after the last tab is closed, so the page
  // offers the way out. The token comes from /api/environment, which only
  // this origin can read.
  function quit(force) {
    var note = el("quit-note");
    note.className = "quit-note";
    note.textContent = "stopping…";
    api("/api/shutdown", {
      method: "POST",
      headers: {"Content-Type": "application/json"},
      body: JSON.stringify({token: env.token, force: !!force})
    }).then(function () {
      el("quit").disabled = true;
      note.className = "quit-note stopped";
      note.textContent = "Stopped. You can close this tab.";
    }).catch(function (e) {
      if (/still going/.test(e.message)) {
        note.textContent = "";
        if (confirm("A run is still going. Stop anyway? Its unfinished results are lost.")) {
          return quit(true);
        }
        return;
      }
      note.className = "quit-note stopped";
      note.textContent = e.message;
    });
  }

  function refreshSidebar() {
    return api("/api/runs").then(function (d) { paintSidebar(d.runs); return d.runs; });
  }

  function markNav(name) {
    var links = document.querySelectorAll("[data-nav]");
    for (var i = 0; i < links.length; i++) {
      links[i].className = links[i].getAttribute("data-nav") === name ? "on" : "";
    }
  }

  // ------------------------------------------------------- screen: setup

  var METHOD_INFO = {
    rdp: ["RDP triplet scan", "fast"],
    maxchi: ["MaxChi", "fast"],
    chimaera: ["Chimaera", "fast"],
    bootscan: ["Bootscan", "slow · needs replicates"],
    siscan: ["SiScan", "medium"]
  };

  function screenNew() {
    markNav("new");
    var d = env.defaults;
    var methodRows = Object.keys(METHOD_INFO).map(function (key) {
      var info = METHOD_INFO[key];
      return '<label class="check"><input type="checkbox" data-method="' + key +
        '" checked><span style="font-weight:600">' + esc(info[0]) +
        '</span><span class="tag">' + esc(info[1]) + "</span></label>";
    }).join("");

    var noIq = !env.backends.iqtree;
    main().innerHTML =
      '<div class="head"><div><h1>New analysis run</h1>' +
      '<p class="sub">Detect recombination among sequences of one virus species.</p>' +
      "</div></div>" +
      '<div id="err"></div>' +
      '<div class="grid2">' +
        '<div>' +
          '<div class="card">' +
            '<div class="step"><span class="n">1</span><h2 style="margin:0">Input sequences</h2></div>' +
            '<label class="drop" id="drop"><input type="file" id="file" accept=".fasta,.fa,.fas,.fna,.txt">' +
            '<svg width="26" height="26" viewBox="0 0 24 24" fill="none" stroke="#0E7490" stroke-width="1.8">' +
            '<path d="M12 16V4"/><path d="M7 9l5-5 5 5"/><path d="M4 17v2a2 2 0 002 2h12a2 2 0 002-2v-2"/></svg>' +
            '<span id="dropmsg"><b>Choose a FASTA file</b><br>' +
            '<span class="sub">aligned, or tick "align first" below</span></span></label>' +
            '<label class="check" style="margin-top:11px"><input type="checkbox" id="align">' +
            'Align with MAFFT first (needed when sequences differ in length)</label>' +
          "</div>" +
          '<div class="card">' +
            '<div class="step"><span class="n">2</span><h2 style="margin:0">Analysis mode</h2></div>' +
            '<label class="check"><input type="radio" name="mode" checked>' +
            '<span style="font-weight:600">Recombination scan</span></label>' +
            '<label class="check off"><input type="radio" name="mode" disabled>' +
            '<span style="font-weight:600">Reassortment</span>' +
            '<span class="tag">not built yet — Phase 4</span></label>' +
          "</div>" +
          '<div class="card">' +
            '<div class="step"><span class="n">3</span><h2 style="margin:0">Parent pool</h2></div>' +
            '<label class="check"><input type="radio" name="pool" checked>' +
            "All sequences in the dataset</label>" +
            '<label class="check off"><input type="radio" name="pool" disabled>' +
            'Built-in reference panel<span class="tag">not built yet</span></label>' +
            '<label class="field" style="margin-top:11px">Candidate parents per query</label>' +
            '<input type="number" id="max_parents" value="' + d.max_parents + '">' +
          "</div>" +
        "</div>" +
        '<div>' +
          '<div class="card">' +
            '<div class="step"><span class="n">4</span><h2 style="margin:0">Detection methods</h2></div>' +
            '<p class="sub" style="margin:0 0 11px">An event is reported when enough of them agree.</p>' +
            methodRows +
          "</div>" +
          '<div class="card">' +
            '<div class="step"><span class="n">5</span><h2 style="margin:0">Parameters</h2></div>' +
            '<div class="grid2">' +
              field("Window (nt)", "window", d.window) +
              field("Step (nt)", "step", d.step) +
              field("p-value cutoff", "alpha", d.alpha, "text") +
              field("Methods must agree", "min_methods", d.min_methods) +
              field("Chimaera window (sites)", "chimaera_sites", d.chimaera_sites) +
              field("Bootscan replicates", "bootscan_replicates", d.bootscan_replicates) +
            "</div>" +
          "</div>" +
          '<div class="card">' +
            '<div class="step"><span class="n">6</span><h2 style="margin:0">Phylogenetic confirmation</h2></div>' +
            '<label class="check"><input type="checkbox" id="confirm" checked>' +
            "Confirm each event with trees from inside and outside the region</label>" +
            '<div class="grid2" style="margin-top:4px">' +
              field("UFBoot replicates", "bootstrap", d.bootstrap) +
              field("Null regions", "null_replicates", d.null_replicates) +
            "</div>" +
            (noIq
              ? '<div class="note warn" style="margin-top:11px">IQ-TREE is not ' +
                "installed, so trees come from the built-in neighbour-joining code " +
                "and the AU topology test cannot run. The other three checks still do.</div>"
              : '<p class="sub" style="margin-top:9px">Trees by IQ-TREE ' +
                esc(env.iqtree_version || "") + " · all four checks available.</p>") +
          "</div>" +
        "</div>" +
      "</div>" +
      '<div class="row" style="border-top:1px solid #E7E5E4;padding-top:15px">' +
        '<span class="sub" id="ready">No file chosen yet.</span><span class="spacer"></span>' +
        '<button class="primary" id="start" disabled>Start analysis</button>' +
      "</div>";

    var uploaded = null;
    var drop = el("drop"), input = el("file");
    ["dragenter", "dragover"].forEach(function (e) {
      drop.addEventListener(e, function (ev) {
        ev.preventDefault(); drop.classList.add("over");
      });
    });
    ["dragleave", "drop"].forEach(function (e) {
      drop.addEventListener(e, function (ev) {
        ev.preventDefault(); drop.classList.remove("over");
      });
    });
    drop.addEventListener("drop", function (ev) {
      if (ev.dataTransfer.files.length) send(ev.dataTransfer.files[0]);
    });
    input.addEventListener("change", function () {
      if (input.files.length) send(input.files[0]);
    });

    function send(file) {
      el("dropmsg").innerHTML = "<b>" + esc(file.name) + "</b><br>" +
        '<span class="sub">uploading…</span>';
      var form = new FormData();
      form.append("file", file, file.name);
      api("/api/upload", {method: "POST", body: form}).then(function (data) {
        uploaded = data.run.id;
        el("dropmsg").innerHTML = "<b>" + esc(data.filename) + "</b><br>" +
          '<span class="sub">' + data.sequences + " sequences</span>";
        el("ready").textContent = "Ready to run.";
        el("start").disabled = false;
      }).catch(function (e) {
        el("dropmsg").innerHTML = "<b>Choose a FASTA file</b>";
        el("err").innerHTML = '<div class="note err">' + esc(e.message) + "</div>";
      });
    }

    el("start").onclick = function () {
      if (!uploaded) return;
      var methods = [];
      document.querySelectorAll("[data-method]").forEach(function (box) {
        if (box.checked) methods.push(box.getAttribute("data-method"));
      });
      var payload = {
        methods: methods,
        align: el("align").checked,
        confirm: el("confirm").checked,
        max_parents: el("max_parents").value
      };
      ["window", "step", "alpha", "min_methods", "chimaera_sites",
       "bootscan_replicates", "bootstrap", "null_replicates"].forEach(function (k) {
        payload[k] = el(k).value;
      });
      el("start").disabled = true;
      api("/api/runs/" + encodeURIComponent(uploaded) + "/start", {
        method: "POST",
        headers: {"Content-Type": "application/json"},
        body: JSON.stringify(payload)
      }).then(function () {
        window.location.hash = "#progress/" + uploaded;
      }).catch(function (e) {
        el("start").disabled = false;
        el("err").innerHTML = '<div class="note err">' + esc(e.message) + "</div>";
      });
    };
  }

  function field(label, id, value, type) {
    return '<div><label class="field">' + esc(label) + "</label>" +
      '<input type="' + (type || "number") + '" id="' + id + '" value="' +
      esc(value) + '"></div>';
  }

  // ---------------------------------------------------- screen: progress

  // Clock times are rendered here, from the epoch seconds the server sends,
  // so they always read in the zone of the computer the person is looking at
  // — the Windows build runs the analysis inside WSL, whose own clock may be
  // set to something else entirely.
  function clockTime(epoch) {
    if (!epoch) return "";
    try {
      return new Date(epoch * 1000).toLocaleString();
    } catch (e) {
      return "";
    }
  }

  function screenProgress(runId) {
    markNav("runs");
    logOffset = 0;
    main().innerHTML =
      '<div class="head"><div><h1 class="mono" id="rid">' + esc(runId) + "</h1>" +
      '<p class="sub" id="rsub"></p></div><div id="rstatus"></div></div>' +
      '<div class="card"><div class="row" style="margin-bottom:10px">' +
      '<b style="font-size:13px">Progress</b><span class="spacer"></span>' +
      '<span class="sub" id="elapsed"></span></div>' +
      '<div class="bar"><div id="barfill" style="width:0%"></div></div>' +
      '<div class="grid4" id="stats" style="margin-top:16px"></div></div>' +
      '<div class="grid2" style="grid-template-columns:320px minmax(0,1fr)">' +
      '<div class="card"><h2>Pipeline steps</h2><div id="steps"></div></div>' +
      '<div class="logbox" id="log"></div></div>' +
      '<div id="done" style="margin-top:14px"></div>';
    poll(runId);
  }

  function poll(runId) {
    clearTimeout(pollTimer);
    api("/api/runs/" + encodeURIComponent(runId) + "?log_offset=" + logOffset)
      .then(function (data) {
        var run = data.run;
        if (!el("steps")) return;
        logOffset += data.log.length;
        paintSteps(run);
        appendLog(data.log);
        el("rsub").textContent =
          run.input_name + " · " + run.steps.length + " steps" +
          (run.started ? " · started " + clockTime(run.started) : "");
        el("rstatus").innerHTML = statusPill(run);
        el("elapsed").textContent =
          "elapsed " + Math.round(run.elapsed) + "s" +
          (run.finished ? " · finished " + clockTime(run.finished) : "");
        var done = run.steps.filter(function (s) {
          return s.state === "done" || s.state === "skipped";
        }).length;
        el("barfill").style.width =
          Math.round(100 * done / run.steps.length) + "%";
        paintRunStats(run);
        if (run.status === "running" || run.status === "queued") {
          pollTimer = setTimeout(function () { poll(runId); }, 1200);
        } else if (run.status === "done") {
          el("done").innerHTML =
            '<a class="btn" href="#results/' + encodeURIComponent(runId) +
            '">See the results →</a>';
          refreshSidebar();
        } else {
          el("done").innerHTML = '<div class="note err"><b>The run failed.</b><br>' +
            esc(run.error) + "</div>";
          refreshSidebar();
        }
      })
      .catch(function (e) { fail(e.message); });
  }

  function statusPill(run) {
    var cls = {done: "good", running: "info", failed: "bad"}[run.status] || "";
    return '<span class="pill ' + cls + '">' + esc(run.status) + "</span>";
  }

  function paintSteps(run) {
    el("steps").innerHTML = run.steps.map(function (s) {
      var icon, colour;
      if (s.state === "done") { icon = "✓"; colour = "#15803D"; }
      else if (s.state === "running") { icon = "◐"; colour = "#0E7490"; }
      else if (s.state === "skipped") { icon = "–"; colour = "#78716C"; }
      else { icon = "○"; colour = "#D6D3D1"; }
      var active = s.state === "running"
        ? "background:#F0FDFA;border:1px solid #99F6E4;" : "";
      return '<div style="display:flex;gap:9px;align-items:flex-start;padding:7px 9px;' +
        'margin:0 -9px;border-radius:7px;' + active + '">' +
        '<span style="color:' + colour + ';font-weight:700;width:14px">' + icon + "</span>" +
        '<div style="flex:1;min-width:0"><div style="font-size:12.5px;font-weight:' +
        (s.state === "running" ? "600" : "400") + '">' + esc(s.label) + "</div>" +
        (s.detail ? '<div class="sub" style="font-size:11px">' + esc(s.detail) +
          "</div>" : "") + "</div>" +
        '<span class="sub mono" style="font-size:11px">' + esc(secs(s.seconds)) +
        "</span></div>";
    }).join("");
  }

  function paintRunStats(run) {
    var s = run.summary || {};
    var cells = [
      ["Sequences", s.sequences], ["Tests", s.tests],
      ["Events", s.events], ["Candidates", s.candidates]
    ];
    el("stats").innerHTML = cells.map(function (c) {
      return '<div class="stat"><div class="k">' + esc(c[0]) + "</div>" +
        '<div class="v">' + (c[1] === undefined ? "—" : c[1]) + "</div></div>";
    }).join("");
  }

  function appendLog(lines) {
    if (!lines.length) return;
    var box = el("log");
    var stick = box.scrollTop + box.clientHeight >= box.scrollHeight - 24;
    box.insertAdjacentHTML("beforeend", lines.map(function (l) {
      return '<div class="' + esc(l.level) + '">' + esc(l.text) + "</div>";
    }).join(""));
    if (stick) box.scrollTop = box.scrollHeight;
  }

  // ----------------------------------------------------- screen: results

  function screenResults(runId) {
    markNav("runs");
    clearTimeout(pollTimer);
    Promise.all([
      api("/api/runs/" + encodeURIComponent(runId)),
      api("/api/runs/" + encodeURIComponent(runId) + "/events")
    ]).then(function (both) {
      var run = both[0].run, data = both[1];
      if (run.status === "running") { window.location.hash = "#progress/" + runId; return; }
      if (run.status === "failed") {
        main().innerHTML = '<div class="note err"><b>This run failed.</b><br>' +
          esc(run.error) + "</div>";
        return;
      }
      var base = "/api/runs/" + encodeURIComponent(runId);
      var s = run.summary || {};
      var verdictBits = Object.keys(s.verdicts || {}).map(function (v) {
        return "<b>" + s.verdicts[v] + "</b> " + esc(v.replace("_", " "));
      }).join(", ");

      main().innerHTML =
        '<div class="head"><div><h1>Detected events</h1>' +
        '<p class="sub mono">' + esc(run.id) + " · " + esc(run.input_name) +
        " · " + num(s.sequences) + " sequences · " + num(s.tests) +
        " tests" + (run.finished ? " · finished " + esc(clockTime(run.finished)) : "") +
        "</p></div><div class=\"row\">" +
        '<a class="btn" href="' + base + '/file/report.html" target="_blank">Open report</a>' +
        '<a class="btn" href="' + base + '/file/events.csv">events.csv</a>' +
        '<a class="btn" href="' + base + '/figures.zip">All figures</a>' +
        '<a class="btn" href="' + base + '/bundle.zip">Everything</a>' +
        "</div></div>" +
        '<div class="card"><div class="row" style="gap:28px;font-size:12.5px">' +
        "<span><b>" + num(s.events) + "</b> reported events</span>" +
        "<span><b>" + num(s.candidates) + "</b> single-method candidates</span>" +
        "<span>PHI test p = " + fmtP(s.phi_p) + "</span>" +
        (verdictBits ? "<span>phylogeny: " + verdictBits + "</span>" : "") +
        "</div></div>" +
        mapCard(data) +
        '<div class="card" style="padding:0;overflow:hidden">' + eventsTable(data) +
        "</div>" +
        '<div class="note plain">Every event here is a statistical hypothesis. ' +
        "Open one to read the similarity plot, the tanglegram and the checks behind " +
        "its verdict before reporting it.</div>";

      document.querySelectorAll("tr[data-key]").forEach(function (row) {
        row.onclick = function () {
          window.location.hash = "#event/" + encodeURIComponent(runId) + "/" +
            encodeURIComponent(row.getAttribute("data-key"));
        };
      });
    }).catch(function (e) { fail(e.message); });
  }

  function mapCard(data) {
    var length = data.alignment_length || 0;
    if (!length || !data.events.length) return "";
    var segs = data.events.map(function (ev) {
      var left = 100 * (ev.start - 1) / length;
      var width = Math.max(100 * (ev.end - ev.start + 1) / length, 0.5);
      var colour = ev.verdict === "confirmed" ? "#0E7490"
        : ev.verdict === "not_confirmed" ? "#DC2626" : "#C2410C";
      return '<div class="map"><div class="track"></div>' +
        '<div class="seg" style="left:' + left.toFixed(2) + "%;width:" +
        width.toFixed(2) + "%;background:" + colour + '" title="' +
        esc(ev.query + " " + ev.start + "-" + ev.end) + '"></div>' +
        '<div style="position:absolute;left:0;top:-2px;font-size:10.5px;color:#57534E" ' +
        'class="mono">' + esc(ev.query) + "</div></div>";
    }).join("");
    return '<div class="card"><h2>Breakpoint map · ' + length + " nt</h2>" + segs +
      '<div class="axis"><span>1</span><span>' + Math.round(length / 2) +
      "</span><span>" + length + "</span></div></div>";
  }

  function eventsTable(data) {
    if (!data.events.length) {
      return '<div style="padding:18px" class="sub">No event reached the ' +
        "consensus threshold.</div>";
    }
    var showVerdict = data.events.some(function (e) { return e.verdict; });
    var rows = data.events.map(function (ev) {
      var key = ev.query + "|" + ev.parent_major + "|" + ev.parent_minor;
      var cls = {confirmed: "good", not_confirmed: "bad", inconclusive: "warn"}[ev.verdict] || "";
      return '<tr class="clickable" data-key="' + esc(key) + '">' +
        '<td class="mono"><b>' + esc(ev.query) + "</b></td>" +
        '<td class="mono">' + esc(ev.parent_major) + "</td>" +
        '<td class="mono">' + esc(ev.parent_minor) + "</td>" +
        '<td class="mono">' + ev.start + "–" + ev.end + "</td>" +
        '<td class="mono">' + ev.length + "</td>" +
        '<td class="mono">' + fmtP(ev.best_p) + "</td>" +
        '<td><span class="pill">' + ev.n_methods + "</span></td>" +
        (showVerdict ? '<td><span class="pill ' + cls + '">' +
          esc((ev.verdict || "—").replace("_", " ")) + "</span></td>" : "") +
        "</tr>";
    }).join("");
    return "<table><thead><tr><th>Recombinant</th><th>Major parent</th>" +
      "<th>Minor parent</th><th>Region</th><th>Length</th><th>Best p</th>" +
      "<th>Methods</th>" + (showVerdict ? "<th>Phylogeny</th>" : "") +
      "</tr></thead><tbody>" + rows + "</tbody></table>";
  }

  // ------------------------------------------------------ screen: event

  function screenEvent(runId, key) {
    markNav("runs");
    clearTimeout(pollTimer);
    api("/api/runs/" + encodeURIComponent(runId) + "/events").then(function (data) {
      var ev = data.events.filter(function (e) {
        return (e.query + "|" + e.parent_major + "|" + e.parent_minor) === key;
      })[0];
      if (!ev) { fail("That event is not in this run."); return; }
      var conf = (data.confirmations || {})[key];
      var files = (data.figures || {})[key] || [];

      main().innerHTML =
        '<a class="back" href="#results/' + encodeURIComponent(runId) + '">← All events</a>' +
        '<div class="head"><div><h1 class="mono">' + esc(ev.query) + "</h1>" +
        '<p class="sub">major ' + esc(ev.parent_major) + " · minor " +
        esc(ev.parent_minor) + " · region " + ev.start + "–" + ev.end +
        " (" + ev.length + " nt)</p></div></div>" +
        (conf ? verdictBox(conf) : "") +
        '<div class="grid2"><div id="figs"></div><div id="side"></div></div>';

      var figs = el("figs");
      var captions = {
        similarity: "Similarity plot",
        tanglegram: "Tanglegram — outside vs inside the region",
        "null-distribution": "Topology difference against random regions"
      };
      ["similarity", "tanglegram", "null-distribution"].forEach(function (kind) {
        var file = files.filter(function (f) {
          return f.indexOf("." + kind + ".svg") !== -1;
        })[0];
        if (file) figs.appendChild(figureBlock(runId, file, captions[kind]));
      });
      if (!files.length) {
        figs.innerHTML = '<div class="note plain">No figure was produced for ' +
          "this event.</div>";
      }

      el("side").innerHTML =
        (conf ? checksCard(conf) : "") +
        methodsCard(ev) +
        (conf ? numbersCard(conf) : "");
    }).catch(function (e) { fail(e.message); });
  }

  function verdictBox(conf) {
    var v = conf.verdict || "inconclusive";
    var titles = {confirmed: "Confirmed", inconclusive: "Inconclusive",
                  not_confirmed: "Not confirmed"};
    return '<div class="verdict ' + esc(v) + '"><b>' + esc(titles[v] || v) +
      "</b> — " + esc(conf.verdict_reason || "") + "</div>";
  }

  function checksCard(conf) {
    var rows = (conf.checks || []).map(function (c) {
      return "<tr><td>" + esc(c.name) + '</td><td class="' + esc(c.status) + '">' +
        esc(c.status) + "</td><td>" + esc(c.detail) + "</td></tr>";
    }).join("");
    return '<div class="card"><h2>Confirmation checks</h2>' +
      '<table class="checks"><tbody>' + rows + "</tbody></table>" +
      '<p class="sub" style="margin-top:9px">trees: ' + esc(conf.tree_backend || "") +
      " · " + esc(conf.tree_model || "") +
      (conf.outgroup ? " · outgroup " + esc(conf.outgroup) : "") + "</p></div>";
  }

  function numbersCard(conf) {
    var pairs = [
      ["Support inside / outside", num(conf.support_in) + " / " + num(conf.support_out)],
      ["AU p inside / outside", fmtP(conf.au_p_in) + " / " + fmtP(conf.au_p_out)],
      ["nRF (p)", num(conf.nrf) + " (" + fmtP(conf.nrf_p) + ")"],
      ["Quartet inside / outside", num(conf.quartet_in) + " / " + num(conf.quartet_out)],
      ["Distance to minor parent", num(conf.patristic_in) + " inside, " +
        num(conf.patristic_out) + " outside"]
    ];
    return '<div class="card"><h2>Numbers behind the verdict</h2><table><tbody>' +
      pairs.map(function (p) {
        return '<tr><td style="color:#57534E">' + esc(p[0]) +
          '</td><td class="mono" style="text-align:right">' + esc(p[1]) + "</td></tr>";
      }).join("") + "</tbody></table></div>";
  }

  function methodsCard(ev) {
    var parts = String(ev.methods || "").split(";").filter(Boolean);
    var rows = parts.map(function (p) {
      var bits = p.split("=");
      return '<tr><td style="color:#57534E">' + esc(bits[0]) +
        '</td><td class="mono" style="text-align:right">' + fmtP(bits[1]) + "</td></tr>";
    }).join("");
    return '<div class="card"><h2>Per-method p-values</h2><table><tbody>' + rows +
      "</tbody></table>" +
      (ev.alt_minor_parents
        ? '<p class="sub" style="margin-top:9px">' + ev.alt_major_parents +
          " interchangeable major parents, " + ev.alt_minor_parents +
          " minor. Which individual sequence donated the region cannot be " +
          "settled by a scan.</p>"
        : "") + "</div>";
  }

  // --------------------------------------------------------- screen: runs

  function screenRuns() {
    markNav("runs");
    clearTimeout(pollTimer);
    api("/api/runs").then(function (data) {
      paintSidebar(data.runs);
      if (!data.runs.length) {
        main().innerHTML = '<h1>Runs</h1><p class="sub">Nothing here yet. ' +
          '<a href="#new">Start a run</a>.</p>';
        return;
      }
      var rows = data.runs.map(function (r) {
        var s = r.summary || {};
        var target = r.status === "running" ? "#progress/" : "#results/";
        return '<tr class="clickable" data-go="' + target + encodeURIComponent(r.id) +
          '"><td class="mono">' + esc(r.id) + "</td><td>" + esc(r.input_name) +
          "</td><td>" + num(s.sequences) + "</td><td>" + num(s.events) +
          '</td><td><span class="pill ' +
          ({done: "good", running: "info", failed: "bad"}[r.status] || "") + '">' +
          esc(r.status) + "</span></td><td class=\"mono\">" +
          Math.round(r.elapsed) + "s</td></tr>";
      }).join("");
      main().innerHTML = '<div class="head"><h1>Runs</h1></div>' +
        '<div class="card" style="padding:0;overflow:hidden"><table><thead><tr>' +
        "<th>Run</th><th>Input</th><th>Sequences</th><th>Events</th><th>Status</th>" +
        "<th>Time</th></tr></thead><tbody>" + rows + "</tbody></table></div>";
      document.querySelectorAll("tr[data-go]").forEach(function (row) {
        row.onclick = function () { window.location.hash = row.getAttribute("data-go"); };
      });
    }).catch(function (e) { fail(e.message); });
  }

  // ------------------------------------------------------------- routing

  function route() {
    var hash = window.location.hash.replace(/^#/, "");
    var parts = hash.split("/").map(decodeURIComponent);
    clearTimeout(pollTimer);
    if (!hash || parts[0] === "new") return screenNew();
    if (parts[0] === "runs") return screenRuns();
    if (parts[0] === "progress" && parts[1]) return screenProgress(parts[1]);
    if (parts[0] === "results" && parts[1]) return screenResults(parts[1]);
    if (parts[0] === "event" && parts[2]) return screenEvent(parts[1], parts[2]);
    screenNew();
  }

  window.addEventListener("hashchange", route);
  el("quit").addEventListener("click", function () { quit(false); });

  api("/api/environment").then(function (data) {
    env = data;
    paintEnv();
    return refreshSidebar();
  }).then(route).catch(function (e) {
    fail("Could not reach the RecombiScan server: " + e.message);
  });
})();
