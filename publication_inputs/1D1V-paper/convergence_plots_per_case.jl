using Dates
using LaTeXStrings
using makie_post_processing
using makie_post_processing: regrid_variable, _run_info_to_coords
using makie_post_processing.CairoMakie
using makie_post_processing.moment_kinetics.calculus: integral_nd

function get_error(ri, ri_highres, variable_name::String, atol::Number,
                   relative_error::Bool, tind::Integer)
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
    if ndims(err) == 2
        # Dims = {z,r}
        error_rms = sqrt(integral_nd(@view(error_integrand[:,1]), z) / z.L)
    elseif ndims(err) == 3
        # Dims = {z,r,species}
        error_rms = sqrt(integral_nd(@view(error_integrand[:,1,1]), z) / z.L)
    elseif ndims(err) == 5
        # Dims = {vpa,vperp,z,r,species}
        vpa = ri_highres.vpa
        error_rms = sqrt(integral_nd(@view(error_integrand[:,1,:,1]), vpa, z) / (vpa.L * z.L))
    end
    error_max = maximum(abs.(err))

    return error_rms, error_max, err
end

function plot_error_scaling(case::String, variable_name::String, ax, highres_N::Number,
                            lowres_N_list::AbstractVector, output_dir::String;
                            atol=1.0e-12, expected_order::Number=2, tind::Integer=-1)
    println("$case $variable_name")

    function get_name(N)
        return joinpath("runs-cirrus", case * "-$(N)el")
    end

    ri_highres = redirect_stdout(devnull) do
        get_run_info(get_name(highres_N); dfns=true)
    end

    #relative_error = (variable_name == "f")
    relative_error = false

    error_rms_list = Float64[]
    error_max_list = Float64[]
    open(joinpath(output_dir, "errors.txt"), "a") do io
        for N ∈ lowres_N_list
            ri = redirect_stdout(devnull) do
                get_run_info(get_name(N); dfns=true)
            end
            error_rms, error_max, err = get_error(ri, ri_highres, variable_name, atol,
                                                  relative_error, tind)
            println("    N=$N error_rms=$error_rms error_max=$error_max")
            push!(error_rms_list, error_rms)
            push!(error_max_list, error_max)

            # Use these plots to check where errors in shape function are located.
            if ndims(err) == 5
                fig, _, hm = heatmap(ri_highres.vpa.grid, ri_highres.z.grid, err[:,1,:,1,1])
                Colorbar(fig[1,2], hm)
                save(joinpath(output_dir, "$(variable_name)_err$N.pdf"), fig)
                fig, _, hm = heatmap(ri.vpa.grid, ri.z.grid, get_variable(ri, variable_name; it=tind, is=1, ir=1, ivperp=1))
                Colorbar(fig[1,2], hm)
                save(joinpath(output_dir, "$(variable_name)_f$N.pdf"), fig)
            elseif ndims(err) == 3
                fig, _, l = lines(ri_highres.z.grid, err[:,1,1])
                save(joinpath(output_dir, "$(variable_name)_err$N.pdf"), fig)
                fig, _, l = lines(ri.z.grid, get_variable(ri, variable_name; it=tind, is=1, ir=1))
                save(joinpath(output_dir, "$(variable_name)_$N.pdf"), fig)
            end

            println(io, "$(now()) $(ri.run_name) $variable_name atol=$atol N=$N error_rms=$error_rms error_max=$error_max")
        end
    end

    # Plots for rms errors.
    #######################

    ymin = minimum(error_rms_list)
    ymax = maximum(error_rms_list)

    # Plot simulation errors
    s = scatterlines!(ax, lowres_N_list, error_rms_list; marker=:x, linestyle=:solid,
                      label="$variable_name")

#    # Plot N^(-expected_order) scaling to see if it fits.
#    scaling_line_rms = @. error_rms_list[end] * (lowres_N_list[end] / lowres_N_list)^expected_order
#    lines!(ax, lowres_N_list, scaling_line_rms; color=plot_color, linestyle=:dot)

    # Plots for max errors.
    #######################

    # Plot simulation errors
    scatterlines!(ax, lowres_N_list, error_max_list; marker=:rect, linestyle=:dot,
                  color=s.color)

    ymin = min(ymin, minimum(error_max_list))
    ymax = max(ymax, maximum(error_max_list))

#    # Plot N^(-expected_order) scaling to see if it fits.
#    scaling_line_max = @. error_max_list[end] * (lowres_N_list[end] / lowres_N_list)^expected_order
#    lines!(ax, lowres_N_list, scaling_line_max; color=plot_color, linestyle=:dash)

    return ymin, ymax
end

function make_convergence_plots(case, label=nothing; tind=-1, expected_order=2)
    output_dir = joinpath("comparison_plots", "compare-cirrus-$(case)-mk")
    highres_N = 256
    lowres_N_list = [32, 64, 128]
    mkpath(output_dir)

    with_theme(theme_latexfonts()) do
        fig = Figure()
        ax = Axis(fig[1,1], yscale=log10, xscale=log2, xticks=lowres_N_list,
                  xgridvisible=false, ygridvisible=false, xlabel=L"N", ylabel="Error")

        ymin = Inf
        ymax = -Inf
        for variable_name ∈ ["density", "parallel_particle_flux", "pressure", "f",]
            this_ymin, this_ymax = plot_error_scaling(case, variable_name, ax, highres_N,
                                                      lowres_N_list, output_dir; tind,
                                                      expected_order)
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

        if label !== nothing
            text!(fig.scene, 0.01, 0.98; text=label, space=:relative, align=(:left, :top))
        end

        plot_name = "$case-error.pdf"
        plot_name_legend = "$case-error_with_legend.pdf"

        save(joinpath(output_dir, plot_name), fig)

        #Legend(fig[2,1], ax; tellwidth=false, tellheight=true)
        Legend(fig[1,2], ax)
        save(joinpath(output_dir, plot_name_legend), fig)
    end
end

function make_all_convergence_plots()
    cases = [("central-ion-source-Krook", "(a)"),
             ("flat-ion-source-Krook", "(b)"),
             ("wall-plus-central-ion-source-Krook", "(c)"),
            ]
    for (case, label) ∈ cases
        make_convergence_plots(case, label)
    end

    make_convergence_plots("periodic-Krook"; tind=9, expected_order=4)

    return nothing
end

make_all_convergence_plots()
