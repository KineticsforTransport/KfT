using makie_post_processing
using MakieExtra

function plot_scan_profiles(prefix, fig_row)
    N_list = [32, 64, 128, 256]

    for (j, (varname, varsym)) ∈ enumerate(("density", L"n"),
                                           ("parallel_flow", L"u_\parallel"),
                                           ("temperature", L"T"),
                                          )
        ax = Axis(fig_row[1,j], xlabel=L"z", ylabel=varsym)
        ax_inset = Axis(fig_row[1,j], xlabel=L"z", ylabel=varsym,
                        width=Relative(0.3), height=Relative(0.3),
                        halign=0.05, valign=0.95)

        for N ∈ reverse(N_list)
            ri = get_run_info(prefix * "-$(N)el")

            var = get_variable(ri, varname; it=-1, is=1, ir=1)
            zgrid  = ri.z.grid
            l = lines!(ax, zgrid)

            zrange = 1:searchsortedlast(zgrid, -0.99)
            lines!(ax_inset, zgrid[zrange], var[zrange], color=l.color)

            close(ri)
        end

        zoom_lines!(ax, ax_inset)
    end

    return nothing
end

function plot_all_scan_profiles()
    runs_dir = "runs-cirrus"
    output_dir = "comparison_plots"

    fig = Figure()
    for (i, run) ∈ enumerate(["central-ion-source-Krook",
                              "flat-ion-source-Krook",
                              "wall-plus-central-ion-source-Krook",
                             ])
        @views plot_scan_profiles(joinpath(runs_dir, run), fig[i,:])
    end

    save(joinpath(output_dir, "scan-profiles.pdf"), fig)

    return nothing
end

plot_all_scan_profiles()
