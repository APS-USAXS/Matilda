"""findProperBlankScan with data folders directly under a drive root (review G1).

``Path(folder).parents[1]`` raised IndexError for ``/data`` or ``C:\\data``,
which escaped the GUI worker and left the window in "busy".
"""

from matilda import supportFunctions as sf


def test_folder_directly_under_root_finds_blank():
    blanks = [("/data", "Blank_0010.h5"), ("/data", "Blank_0020.h5")]
    bp, bf = sf.findProperBlankScan("/data", "Sample_0015.h5", blanks)
    assert (bp, bf) == ("/data", "Blank_0010.h5")


def test_root_and_relative_folders_do_not_raise():
    for scan_path in ("/", ".", "data"):
        bp, bf = sf.findProperBlankScan(scan_path, "Sample_0015.h5",
                                        [(scan_path, "Blank_0010.h5")])
        assert (bp, bf) == (scan_path, "Blank_0010.h5")


def test_shallow_blank_against_deep_sample_is_not_matched():
    # Different user roots: the shallow fallback must not invent a match.
    bp, bf = sf.findProperBlankScan("/cycle/user/exp_usaxs", "Sample_0015.h5",
                                    [("/data", "Blank_0010.h5")])
    assert (bp, bf) == (None, None)


def test_deep_paths_unchanged():
    blanks = [("/cycle/user/a_usaxs", "Blank_0010.h5"),
              ("/cycle/other/b_usaxs", "Blank_0012.h5")]
    bp, bf = sf.findProperBlankScan("/cycle/user/c_usaxs", "Sample_0015.h5", blanks)
    # Same grandparent (/cycle) for all three: nearest preceding wins, as before.
    assert (bp, bf) == ("/cycle/other/b_usaxs", "Blank_0012.h5")
