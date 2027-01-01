using Dates
using LaTeXStrings
using makie_post_processing
using makie_post_processing: regrid_variable, _run_info_to_coords
using makie_post_processing.CairoMakie
using makie_post_processing.moment_kinetics.calculus: integral_nd

function get_error(ri, ri_highres, variable_name::String, atol::Number,
                   relative_error::Bool, tind::Integer, max_error::Bool)
    v_highres = get_variable(ri_highres, variable_name; it=tind)
    v_before_interp = get_variable(ri, variable_name; it=tind)
    v = regrid_variable(v_before_interp, _run_info_to_coords(ri_highres),
                        _run_info_to_coords(ri), ri_highres, ri.evolve_density,
                        ri.evolve_n_upar, ri.evolve_p)

    if relative_error
        # Calculate a relative error, with absolute tolerance.
        err = @. (v_highres - v) / (0.5 * (abs(v_highres) + abs(v)) + atol)
    else
        err = @. (v_highres - v)
    end
    println("      max differences ", extrema(v_highres .- v))

    error_integrand = err.^2

    z = ri_highres.z
    if max_error
        this_error = maximum(abs.(err))
    else
        if ndims(err) == 2
            # Dims = {z,r}
            this_error = sqrt(integral_nd(@view(error_integrand[:,1]), z) / z.L)
        elseif ndims(err) == 3
            # Dims = {z,r,species}
            this_error = sqrt(integral_nd(@view(error_integrand[:,1,1]), z) / z.L)
        elseif ndims(err) == 5
            # Dims = {vpa,vperp,z,r,species}
            vpa = ri_highres.vpa
            this_error = sqrt(integral_nd(@view(error_integrand[:,1,:,1]), vpa, z) / (vpa.L * z.L))
        end
    end

    return this_error, err
end

function plot_error_scaling(case::String, variable_name::String, ax, highres_N::Number,
                            lowres_N_list::AbstractVector, output_dir::String;
                            atol=1.0e-12, expected_order::Number=2, tind::Integer=-1,
                            color, marker, linestyle, max_error::Bool=false)
    println("$case $variable_name")

    function get_name(N)
        return joinpath("runs-cirrus", case * "-$(N)el")
    end

    ri_highres = redirect_stdout(devnull) do
        get_run_info(get_name(highres_N); dfns=true)
    end

    #relative_error = (variable_name == "f")
    relative_error = false

    error_list = Float64[]
    open(joinpath(output_dir, "errors.txt"), "a") do io
        for N ∈ lowres_N_list
            ri = redirect_stdout(devnull) do
                get_run_info(get_name(N); dfns=true)
            end
            this_error, err = get_error(ri, ri_highres, variable_name, atol,
                                        relative_error, tind, max_error)
            if max_error
                println("    N=$N error_max=$this_error")
                println(io, "$(now()) $(ri.run_name) $variable_name atol=$atol N=$N error_max=$this_error")
            else
                println("    N=$N error_rms=$this_error")
                println(io, "$(now()) $(ri.run_name) $variable_name atol=$atol N=$N error_rms=$this_error")
            end
            push!(error_list, this_error)
        end
    end

    # Plots for rms errors.
    #######################

    plot_kwargs = Dict{Symbol,Any}()
    if color !== nothing
        plot_kwargs[:color] = color
    end

    ymin = minimum(error_list)
    ymax = maximum(error_list)

    # Plot simulation errors
    s = scatterlines!(ax, lowres_N_list, error_list; marker, linestyle,
                      label="$variable_name $case", plot_kwargs...)

    return ymin, ymax
end

function make_convergence_plots(cases, colors, output_dir; tind=-1, expected_order=2,
                                max_error=false)
    highres_N = 256
    lowres_N_list = [32, 64, 128]
    mkpath(output_dir)

    with_theme(theme_latexfonts()) do
        fig = Figure()
        if max_error
            ylabel = "Maximum error"
        else
            ylabel = "RMS error"
        end
        ax = Axis(fig[1,1]; yscale=log10, xscale=log2, xticks=lowres_N_list,
                  xgridvisible=false, ygridvisible=false, xlabel=L"N", ylabel)

        ymin = Inf
        ymax = -Inf
        for (case, color) ∈ zip(cases, colors), (variable_name, marker, linestyle) ∈ [("density", :x, :solid),
                                                                                      ("parallel_particle_flux", :+, :dash),
                                                                                      ("pressure", :rect, :dot),
                                                                                      ("f", :circle, :dashdot),
                                                                                     ]
            this_ymin, this_ymax = plot_error_scaling(case, variable_name, ax, highres_N,
                                                      lowres_N_list, output_dir; tind,
                                                      expected_order, color, marker,
                                                      linestyle, max_error)
            ymin = min(ymin, this_ymin)
            ymax = max(ymax, this_ymax)
        end

        margin = 0.05

        xmin = minimum(lowres_N_list)
        xmax = maximum(lowres_N_list)
        xfactor = (xmax / xmin)^margin
        xlim = [xmin / xfactor, xmax * xfactor]
        xlims!(ax, xlim)

        yfactor = (ymax / ymin)^margin
        ylim = [ymin / yfactor, ymax * yfactor]
        ylims!(ax, ylim)

        for scale_exponent ∈ collect(-6.0:0.5:6.0)
            scale = @. 10^scale_exponent
            l = lines!(ax, xlim, scale .* xlim.^(-expected_order); color=:black,
                       alpha=0.15, linewidth=0.5)
            translate!(l, 0, 0, -100)
        end

        if max_error
            plot_name = "error_max.pdf"
            plot_name_legend = "error_max_with_legend.pdf"
        else
            plot_name = "error.pdf"
            plot_name_legend = "error_with_legend.pdf"
        end

        save(joinpath(output_dir, plot_name), fig)

        #Legend(fig[2,1], ax; tellwidth=false, tellheight=true)
        Legend(fig[1,2], ax)
        save(joinpath(output_dir, plot_name_legend), fig)
    end
end

function make_all_convergence_plots(; max_error=false)
    output_dir = joinpath("comparison_plots", "compare-cirrus-wall")
    cases = ["central-ion-source-Krook",
             "flat-ion-source-Krook",
             "wall-plus-central-ion-source-Krook",
            ]
    make_convergence_plots(cases, [Cycled(i) for i ∈ 1:length(cases)], output_dir;
                           max_error)

    #output_dir = joinpath("comparison_plots", "compare-cirrus-periodic-Krook-mk")
    #make_convergence_plots(["periodic-Krook"], [nothing], output_dir; tind=9, expected_order=4,
    #                       max_error)

    return nothing
end

make_all_convergence_plots()
make_all_convergence_plots(; max_error=true)
