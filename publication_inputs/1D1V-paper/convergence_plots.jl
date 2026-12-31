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
                            atol=1.0e-12, expected_order::Number=2, tind::Integer=-1,
                            color, marker, linestyle, with_max_error::Bool=false)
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
            if variable_name == "f"
                fig, _, hm = heatmap(ri_highres.vpa.grid, ri_highres.z.grid, err[:,1,:,1,1])
                Colorbar(fig[1,2], hm)
                save(joinpath(output_dir, "$(variable_name)_err$N.pdf"), fig)
                fig, _, hm = heatmap(ri.vpa.grid, ri.z.grid, get_variable(ri, variable_name; it=tind, is=1, ir=1, ivperp=1))
                Colorbar(fig[1,2], hm)
                save(joinpath(output_dir, "$(variable_name)_f$N.pdf"), fig)
            end

            println(io, "$(now()) $(ri.run_name) $variable_name atol=$atol N=$N error_rms=$error_rms error_max=$error_max")
        end
    end

    # Plots for rms errors.
    #######################

    plot_kwargs = Dict{Symbol,Any}()
    if color !== nothing
        plot_kwargs[:color] = color
    end

    # Plot simulation errors
    s = scatterlines!(ax, lowres_N_list, error_rms_list; marker, linestyle,
                      label="$variable_name $case", plot_kwargs...)

#    # Plot N^(-expected_order) scaling to see if it fits.
#    scaling_line_rms = @. error_rms_list[end] * (lowres_N_list[end] / lowres_N_list)^expected_order
#    lines!(ax, lowres_N_list, scaling_line_rms; color=plot_color, linestyle=:dot)

    if with_max_error
        # Plots for max errors.
        #######################

        # Plot simulation errors
        scatter!(ax, lowres_N_list, error_max_list; marker, color=color)

#        # Plot N^(-expected_order) scaling to see if it fits.
#        scaling_line_max = @. error_max_list[end] * (lowres_N_list[end] / lowres_N_list)^expected_order
#        lines!(ax, lowres_N_list, scaling_line_max; color=plot_color, linestyle=:dash)
    end

    return nothing
end

function make_convergence_plots(cases, colors, output_dir; tind=-1, expected_order=2,
                                with_max_error=false)
    highres_N = 256
    lowres_N_list = [32, 64, 128]
    mkpath(output_dir)

    with_theme(theme_latexfonts()) do
        fig = Figure()
        ax = Axis(fig[1,1], yscale=log10, xscale=log2, xticks=lowres_N_list,
                  xgridvisible=false, ygridvisible=false, xlabel=L"N", ylabel="Error")

        for (case, color) ∈ zip(cases, colors), (variable_name, marker, linestyle) ∈ [("density", :x, :solid),
                                                                                      ("parallel_particle_flux", :+, :dash),
                                                                                      ("pressure", :rect, :dot),
                                                                                      ("f", :circle, :dashdot),
                                                                                     ]
            plot_error_scaling(case, variable_name, ax, highres_N, lowres_N_list,
                               output_dir; tind, expected_order, color, marker, linestyle,
                               with_max_error)
        end

        #Legend(fig[2,1], ax; tellwidth=false, tellheight=true)

        if with_max_error
            plot_name = "error_with_max_error.pdf"
        else
            plot_name = "error.pdf"
        end

        save(joinpath(output_dir, plot_name), fig)
    end
end

function make_all_convergence_plots(; with_max_error=false)
    output_dir = joinpath("comparison_plots", "compare-cirrus-wall")
    cases = ["central-ion-source-Krook", "flat-ion-source-Krook",
             "wall-plus-central-ion-source-Krook"]
    make_convergence_plots(cases, [Cycled(i) for i ∈ 1:length(cases)], output_dir;
                           with_max_error)

    output_dir = joinpath("comparison_plots", "compare-cirrus-periodic-Krook")
    make_convergence_plots(["periodic-Krook"], [nothing], output_dir; tind=9, expected_order=4,
                           with_max_error)

    return nothing
end

make_all_convergence_plots()
make_all_convergence_plots(; with_max_error=true)
