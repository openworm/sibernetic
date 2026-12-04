from test_utils import plot_and_save_positions
import sys
import os


def test_worm_alone_half_resolution():

    sim_ref = "test_opencl_worm_alone_half_resolution"
    types_to_plot = {1.2: [0, 60, 124, 300]}  # , 2.1: [0, 60, 124]
    plot_and_save_positions(
        sim_ref,
        sim_dir=os.path.abspath(f"../simulations/{sim_ref}"),
        show_plot="-gui" in sys.argv,
        types_to_plot=types_to_plot,
        indices_to_save=[0, 60],
    )


# main
if __name__ == "__main__":
    test_worm_alone_half_resolution()
