using makie_post_processing
using MakieExtra

function plot_scan_profiles(prefix, fig_row)
    N_list = [32, 64, 128, 256]
    zright = -0.499

    ax = nothing
    for (j, (varname, varsym)) ∈ enumerate([("density", L"n"),
                                            ("parallel_flow", L"u_\parallel"),
                                            ("parallel_temperature", L"T_\parallel"),
                                           ])
        if varname == "parallel_flow" || occursin("/central-ion-source-Krook", prefix)
            halign = 0.18
            valign = 0.9
        else
            halign = 0.3
            valign = 0.15
        end
        ticklabelsize = 10
        ax = Axis(fig_row[1,j], xlabel=L"z", ylabel=varsym)
        ax_inset = Axis(fig_row[1,j];
                        width=Relative(0.3), height=Relative(0.3),
                        halign, valign,
                        xticks=Makie.WilkinsonTicks(2; k_min=2, k_max=2),
                        xticklabelsize=ticklabelsize,
                        yticks=Makie.WilkinsonTicks(3; k_min=3),
                        yticklabelsize=ticklabelsize,
                       )
        translate!(ax_inset.blockscene, 0, 0, 1000)

        for (i, N) ∈ enumerate(N_list)
            ri = get_run_info(prefix * "-$(N)el")

            var = get_variable(ri, varname; it=-1, is=1, ir=1)
            zgrid  = ri.z.grid
            l = lines!(ax, zgrid, var, label=L"N = %$N")
            translate!(l, 0, 0, -i)

            zrange = 1:searchsortedfirst(zgrid, zright)
            l = lines!(ax_inset, zgrid[zrange], var[zrange]; color=l.color)
            translate!(l, 0, 0, 5-i)

            close_run_info(ri)
        end

        xlims!(ax_inset, nothing, zright)
        zoom_lines!(ax, ax_inset; lineattrs=(; alpha=0.0))
    end

    return ax
end

function plot_all_scan_profiles()
    runs_dir = "runs-cirrus"
    output_dir = "comparison_plots"

    with_theme(theme_latexfonts()) do
        fig = Figure(; size=(1200, 800))
        #fig = Figure(; size=(2400, 1600))
        ax = nothing
        for (i, run) ∈ enumerate(["central-ion-source-Krook",
                                  "flat-ion-source-Krook",
                                  "wall-plus-central-ion-source-Krook",
                                 ])
            ax = @views plot_scan_profiles(joinpath(runs_dir, run), fig[i,:])
        end

        Legend(fig[4,1], ax; tellheight=true, tellwidth=false, orientation=:horizontal)
        save(joinpath(output_dir, "scan-profiles.pdf"), fig)
    end

    return nothing
end

plot_all_scan_profiles()
