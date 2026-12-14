# SPIKE, throwaway: a pass over a finished search that tries simpler mechanisms.
# The search only grows mechanisms, so a selection can carry a part the data do not need.
# The pass takes the cross-validated mechanisms of a run, from the largest fitted-parameter
# count down, and fits every mechanism one step simpler than the five best at each count:
#   - a kinetic group put back to rapid equilibrium,
#   - a step or an enzyme form removed,
#   - two kinetic groups that bind the same metabolite merged,
#   - a group made `EqualAI`, a regulator removed or bound in one state only, the whole
#     mechanism made not allosteric.
# The simpler mechanisms are made from the mechanism's text, not by the enumerator. The pass
# then cross-validates the five best per count that the search had not, and applies the
# one-standard-error rule again. trial.jl loads this file on every process and calls
# `simplify_pass`; make_truths.jl uses `simpler` to check a known mechanism.
using EnzymeRates, OptimizationCMAEvolutionStrategy, Random, Statistics, Distributed

# ── A mechanism's text as header lines, step lines and footer lines ──
struct StepLine
    steps::Vector{String}
    tag::String
end
function StepLine(s::AbstractString)
    s = strip(s)
    tag = ""
    if occursin(" :: ", s)
        a, b = split(s, " :: ")
        s, tag = strip(a), strip(b)
    end
    steps = startswith(s, "(") ? strip.(split(chop(s; head = 1, tail = 1), ", ")) : [s]
    StepLine(String.(steps), String(tag))
end
render(l::StepLine) = (length(l.steps) == 1 ? l.steps[1] : "(" * join(l.steps, ", ") * ")") *
                      (l.tag == "" ? "" : " :: " * l.tag)
function text_parts(text)
    ls = split(text, "\n")
    i0 = findfirst(l -> occursin("steps: begin", l), ls)
    i1 = i0 + findfirst(l -> strip(l) == "end", ls[(i0 + 1):end])
    String.(ls[1:i0]), StepLine.(ls[(i0 + 1):(i1 - 1)]), String.(ls[i1:end])
end
# A mechanism in which no group and no regulator tells the two conformations apart is
# written as a plain one.
function mechanism_text(header, lines, footer)
    if all(l -> l.tag in ("", "EqualAI"), lines) &&
       !any(l -> occursin("regulatory_site", l), footer)
        header = filter(l -> !occursin("oligomeric_state", l), header)
        lines = [StepLine(l.steps, "") for l in lines]
    end
    join([header; ["        " * render(l) for l in lines]; footer], "\n")
end
step_sides(step) = (m = match(r"^(.*) (<-->|⇌) (.*)$", step);
                    (String.(split(m[1], " + ")), String(m[2]), String.(split(m[3], " + "))))
isform(t) = startswith(t, "E")
step_forms(step) = (s = step_sides(step); filter(isform, [s[1]; s[3]]))
# The metabolites a step takes up and gives off, and its speed: two groups merge when
# every step of both has the same.
step_shape(step) = (s = step_sides(step);
                    (sort(filter(!isform, s[1])), s[2], sort(filter(!isform, s[3]))))
function forms_connected(lines)
    steps = [s for l in lines for s in l.steps]
    isempty(steps) && return false
    seen = Set(["E"])
    grew = true
    while grew
        grew = false
        for s in steps
            f = step_forms(s)
            if any(in(seen), f) && !all(in(seen), f)
                union!(seen, f)
                grew = true
            end
        end
    end
    all(f -> f in seen, unique(vcat(step_forms.(steps)...)))
end
without_steps(lines, drop) = [StepLine(filter(s -> !drop(s), l.steps), l.tag)
                              for l in lines if any(s -> !drop(s), l.steps)]

"""
Every mechanism text one step simpler than `text`, each with a phrase for what changed.
A text here may not parse or may fit no fewer parameters; the caller checks.
"""
function simpler(text)
    header, lines, footer = text_parts(text)
    out = Tuple{String, String}[]
    for (i, l) in enumerate(lines)
        if any(s -> occursin("<-->", s), l.steps)
            new = copy(lines)
            new[i] = StepLine(replace.(l.steps, "<-->" => "⇌"), l.tag)
            push!(out, ("rapid equilibrium: " * render(l), mechanism_text(header, new, footer)))
        end
        if l.tag in ("NonequalAI", "OnlyA", "OnlyI")
            new = copy(lines)
            new[i] = StepLine(l.steps, "EqualAI")
            push!(out, ("EqualAI: " * render(l), mechanism_text(header, new, footer)))
        end
        for j in (i + 1):length(lines)
            m = lines[j]
            (l.tag == m.tag && length(unique(step_shape.([l.steps; m.steps]))) == 1) || continue
            new = [lines[k] for k in eachindex(lines) if k != j]
            new[i] = StepLine([l.steps; m.steps], l.tag)
            push!(out, ("merged: " * render(l) * " with " * render(m),
                        mechanism_text(header, new, footer)))
        end
    end
    if any(l -> l.tag != "", lines)
        plain = filter(l -> !occursin("regulatory_site", l), footer)
        push!(out, ("not allosteric", mechanism_text(header, [StepLine(l.steps, "EqualAI") for l in lines], plain)))
    end
    steps = [s for l in lines for s in l.steps]
    for s in steps
        new = without_steps(lines, ==(s))
        forms_connected(new) && push!(out, ("without step " * s, mechanism_text(header, new, footer)))
    end
    for f in setdiff(unique(vcat(step_forms.(steps)...)), ["E"])
        count(s -> f in step_forms(s), steps) > 1 || continue
        new = without_steps(lines, s -> f in step_forms(s))
        forms_connected(new) && push!(out, ("without form " * f, mechanism_text(header, new, footer)))
    end
    for (i, l) in enumerate(footer)
        occursin("regulatory_site", l) || continue
        head, list = split(l, ": "; limit = 2)
        regs = String.(split(list, ", "))
        for (j, reg) in enumerate(regs)
            rest = [regs[1:(j - 1)]; regs[(j + 1):end]]
            new = isempty(rest) ? [footer[1:(i - 1)]; footer[(i + 1):end]] :
                  [footer[1:(i - 1)]; head * ": " * join(rest, ", "); footer[(i + 1):end]]
            push!(out, ("without regulator " * reg, mechanism_text(header, lines, new)))
            endswith(reg, "::NonequalAI") || continue
            for state in ("OnlyA", "OnlyI")
                changed = copy(regs)
                changed[j] = replace(reg, "::NonequalAI" => "::" * state)
                new = [footer[1:(i - 1)]; head * ": " * join(changed, ", "); footer[(i + 1):end]]
                push!(out, (state * ": " * reg, mechanism_text(header, lines, new)))
            end
        end
    end
    out
end

# ── Fits, on whichever process pmap gives them to ──
"The fit of the mechanism `text`: `(; loss, params)`, or `nothing` when it has none."
function pass_fit(text, data, Keq, n_restarts)
    try
        m = EnzymeRates.DSL.parse_mechanism(text)
        f = fit_rate_equation(FittingProblem(m, data, Keq), CMAEvolutionStrategyOpt(); n_restarts)
        isfinite(f.loss) ? (; loss = f.loss, params = f.params) : nothing
    catch
        nothing
    end
end
"The loss on group `g` of the mechanism `text` fitted to the other groups."
function pass_fold(text, data, Keq, n_restarts, g)
    m = EnzymeRates.DSL.parse_mechanism(text)
    train, held = findall(!=(g), data.group), findall(==(g), data.group)
    f = fit_rate_equation(FittingProblem(m, map(c -> c[train], data), Keq),
                          CMAEvolutionStrategyOpt(); n_restarts)
    EnzymeRates.test_rate_equation(m, f.params, map(c -> c[held], data), Keq)
end

"""
    simplify_pass(save_dir, data, Keq; required_regulators, n_restarts)

Runs the pass on the finished search in `save_dir` and writes `simplify_pass.csv` (every
mechanism it fitted) and `simplify_pass.log` there. A simpler mechanism keeps every
regulator named in `required_regulators`.
"""
function simplify_pass(save_dir, data, Keq; required_regulators = String[], n_restarts = 20,
                       n_cv_candidates = 5)
    cvdf = CSV.read(joinpath(save_dir, "loocv_results.csv"), DataFrame)
    progress = read(joinpath(save_dir, "progress.log"), String)
    before = match(r"Selected: key=(\w+)", progress)[1]
    key_of(m) = EnzymeRates.Derivation.rate_equation_dedup_key(m).key
    keeps_required(t) = all(r -> any(l -> occursin("regulatory_site", l) &&
                                          occursin(Regex("\\b$r::"), l), split(t, "\n")),
                            required_regulators)
    # key => (; n, loss, text, cv, se, what); `what` is "search" for the search's own rows.
    table = Dict{String, Any}(String(r.key) => (; n = Int(r.n_params), loss = Float64(r.loss),
        text = String(r.mechanism), cv = Float64(r.cv_score), se = Float64(r.cv_score_se),
        what = "search") for r in eachrow(cvdf))
    best_at(n) = first(sort!([k for (k, v) in table if v.n == n]; by = k -> table[k].loss),
                       n_cv_candidates)
    tried = Set(keys(table))
    n_fits = 0
    for n in maximum(v.n for v in values(table)):-1:1
        candidates = Tuple{String, Int, String, String}[]
        for parent in best_at(n), (what, t) in simpler(table[parent].text)
            keeps_required(t) || continue
            m = try EnzymeRates.DSL.parse_mechanism(t) catch; continue end
            np = length(parameters(m))
            np < n || continue
            k = try key_of(m) catch; continue end
            k in tried && continue
            push!(tried, k)
            push!(candidates, (k, np, t, what * " | from " * first(parent, 8)))
        end
        fits = pmap(c -> pass_fit(c[3], data, Keq, n_restarts), candidates)
        n_fits += length(candidates)
        for ((k, np, t, what), f) in zip(candidates, fits)
            f === nothing || (table[k] = (; n = np, loss = f.loss, text = t, cv = NaN, se = NaN, what))
        end
    end
    counts = sort!(unique(v.n for v in values(table)))
    finalists = [k for n in counts for k in best_at(n)]
    groups = unique(data.group)
    todo = [k for k in finalists if isnan(table[k].cv)]
    scores = pmap(x -> pass_fold(table[x[1]].text, data, Keq, n_restarts, x[2]),
                  [(k, g) for k in todo for g in groups])
    for (i, k) in enumerate(todo)
        s = scores[((i - 1) * length(groups) + 1):(i * length(groups))]
        table[k] = merge(table[k], (; cv = mean(s), se = std(s) / sqrt(length(s))))
    end
    # The one-standard-error rule: the fewest fitted parameters within one standard error
    # of the lowest cv_score, and the lowest cv_score at that count.
    lowest = argmin(k -> table[k].cv, finalists)
    cutoff = table[lowest].cv + table[lowest].se
    passing = [k for k in finalists if table[k].cv <= cutoff]
    fewest = minimum(table[k].n for k in passing)
    after = argmin(k -> table[k].cv, [k for k in passing if table[k].n == fewest])
    new = [k for (k, v) in table if v.what != "search"]
    CSV.write(joinpath(save_dir, "simplify_pass.csv"),
              DataFrame(key = new, n_params = [table[k].n for k in new],
                        loss = [table[k].loss for k in new], cv_score = [table[k].cv for k in new],
                        cv_score_se = [table[k].se for k in new],
                        what = [table[k].what for k in new],
                        mechanism = [table[k].text for k in new]))
    open(joinpath(save_dir, "simplify_pass.log"), "w") do io
        println(io, "Simpler mechanisms tried: $n_fits; fitted: $(length(new)); among the ",
                "$n_cv_candidates best of their count and cross-validated: $(length(todo))")
        println(io, "Before the pass: key=$before, n_params=$(table[before].n), ",
                "loss=$(table[before].loss), cv_score=$(table[before].cv)")
        println(io, "After the pass: key=$after, n_params=$(table[after].n), ",
                "loss=$(table[after].loss), cv_score=$(table[after].cv), ",
                "cv_score_se=$(table[after].se)")
        println(io, after == before ? "The selection is unchanged." :
                    "The selection changed ($(table[after].what)):\n$(table[after].text)")
    end
    print(read(joinpath(save_dir, "simplify_pass.log"), String))
end
