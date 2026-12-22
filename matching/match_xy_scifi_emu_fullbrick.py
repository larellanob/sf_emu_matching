import ROOT
ROOT.gROOT.SetBatch(True)
import fedrarootlogon
import rootUtils as ut
ROOT.gStyle.SetOptStat(0)
ROOT.gStyle.SetPadRightMargin(0.145)
ROOT.gStyle.SetPadLeftMargin(0.125)
ROOT.gStyle.SetPadTopMargin(0.125)
ROOT.gStyle.SetTitleOffset(0.9,"z")
ROOT.gStyle.SetLegendBorderSize(0)

import utils.cell_geometry as cell_geom
import numpy as np
from scipy.spatial import cKDTree
from array import array

from argparse import ArgumentParser
parser = ArgumentParser()
parser.add_argument("--cellx", dest="cellx",default=0,type=int, help="If default, runs all X in a loop")
parser.add_argument("--celly", dest="celly",default=0,type=int, help="If default, runs all Y in a loop")
parser.add_argument("--xmin", dest="xmin",default=0,type=float)
parser.add_argument("--xmax", dest="xmax",default=0,type=float)
parser.add_argument("--ymin", dest="ymin",default=0,type=float)
parser.add_argument("--ymax", dest="ymax",default=0,type=float)
parser.add_argument("--step", dest="step",default=0,type=float)
parser.add_argument("--thres", dest="thres",default=0.06,type=float)
parser.add_argument("--goff", action='store_true')
parser.add_argument("--input_emu", required=True)
parser.add_argument("--input_scifi", required=True)
parser.add_argument("--data", action='store_true')
parser.add_argument("--brick", type=int, required=True)
parser.add_argument("--output_tag", default="")
parser.add_argument("--tgr_sfi", default="tgr_reco")
parser.add_argument("--fit", action='store_true')
parser.add_argument("--workdir", dest="workdir", default="/afs/cern.ch/user/l/luarella/work-luarella/public/sf_emu_matching")
parser.add_argument("--match_tree", type=str, default="")

args = parser.parse_args()

# input files
print("Scifi file\n",args.input_scifi)
tfile_scifi = ROOT.TFile(args.input_scifi)
ttree_scifi = tfile_scifi.Get("cbmsim")
    
print("Emu file\n",args.input_emu)
tfile_emu = ROOT.TFile(args.input_emu)
ttree_emu = tfile_emu.Get("emu_match")

# capture scifi info in dict
points_sfi = {
    "x": np.array([entry.s2_reco_x for entry in ttree_scifi]),
    "y": np.array([entry.s2_reco_y for entry in ttree_scifi]),
    "run": np.array([entry.EventHeader.GetRunId() for entry in ttree_scifi]),
    "event": np.array([entry.EventHeader.GetEventNumber() for entry in ttree_scifi])    
}

# make a TGraphs anyway
tgr_sfi = ROOT.TGraph(
    len(points_sfi["x"]),
        points_sfi["x"],
        points_sfi["y"]
)
tgr_sfi.SetMarkerColor(ROOT.kRed)
tgr_sfi.SetMarkerStyle(52)
tgr_sfi.SetMarkerSize(3)
tgr_sfi_truth = tfile_scifi.Get("tgr_true")
if tgr_sfi_truth != None:
    tgr_sfi_truth.SetMarkerColor(ROOT.kGreen)
    tgr_sfi_truth.SetMarkerStyle(50)
    tgr_sfi_truth.SetMarkerSize(3)

def make_point_tree(points):
    # make tree using scifi (the one who is static)
    points = np.column_stack((points["x"], points["y"]))
    return cKDTree(points)

def how_many_nearby(points_set, kdtree, thres=0.06):
    points1 = np.column_stack((points_set["x"], points_set["y"]))

    # numbe of points in kdtree within threshold of each point in tgr1
    nearby = kdtree.query_ball_point(points1,thres)

    # count points in tgr1 that have at least one point nearby in kdtree
    nmatches = sum(bool(matches) for matches in nearby)

    npairs = sum(len(matches) for matches in nearby)

    pairs = [ (i,j) for i, matches in enumerate(nearby) for j in matches ]

    return nmatches, npairs, pairs

ROOT.gStyle.SetPadLeftMargin(0.150)

c = ROOT.TCanvas()
c.SetCanvasSize(1100,1000)
out_pdf = f"img/match_xy_scifi_emu_brick{args.brick}_th{args.thres}_step{args.step}.pdf"
if args.data:
    out_pdf = out_pdf.replace(".pdf","_data.pdf")
if args.output_tag != "":
    out_pdf = out_pdf.replace(".pdf", f"_{args.output_tag}.pdf")
    
if not args.goff:
    c.Print(f"{out_pdf}[")

# capture emu into dict
points_emu = {
    "x": np.array([entry.shw_x_end for entry in ttree_emu]),
    "y": np.array([entry.shw_y_end for entry in ttree_emu]),
    "cellx": np.array([entry.shw_cell_x for entry in ttree_emu]),
    "celly": np.array([entry.shw_cell_y for entry in ttree_emu]),
    "tracks": [
        np.array(entry.clus_tracks)
        for entry in ttree_emu
    ]
}
    
# combine all tgraphs in a full brick tgraph
tgr_brick = ROOT.TGraph()
tgr_emu = tfile_emu.Get(f"tgr_full")
if tgr_emu == None:
    print(f"Could not find tgr_emu! Exiting.")
    exit()
else:
    for point in range(tgr_emu.GetN()):
        pointx = tgr_emu.GetPointX(point)
        pointy = tgr_emu.GetPointY(point)
        tgr_brick.AddPoint(pointx, pointy)

# arrays of original x,y positions of points_emu
x_orig = points_emu["x"].copy()
y_orig = points_emu["y"].copy()

# actually, we need them in scifi coordinates, call to utils/cell_geometry.py
x_orig_sfi, y_orig_sfi = cell_geom.emu_to_sf(
    x_orig, y_orig, args.brick
)

def translate_points(points, x_orig, y_orig, tx, ty):
    points["x"] = x_orig + tx
    points["y"] = y_orig + ty

print(f"full brick points: {tgr_brick.GetN()}")

# kd-tree on scifi
kdtree = make_point_tree(points_sfi)

# loop over translations, fill th2f with n coincidences
nbinsx = int(round((args.xmax-args.xmin)/args.step,5))+1
nbinsy = int(round((args.ymax-args.ymin)/args.step,5))+1
halfstep = 0.5*args.step


th2_coincidences = ROOT.TH2F("th2_coincidences",
                             f"#splitline{{Number of coincidences between Scifi-emulsion, brick {args.brick}}}{{Step size: {args.step} (cm), threshold: {args.thres:.3f} (cm)}};Emulsion displacement in #it{{x}} (cm);Emulsion displacement in #it{{y}} (cm)",
                             nbinsx, args.xmin-halfstep, args.xmax+halfstep,
                             nbinsy, args.ymin-halfstep, args.ymax+halfstep)
th2_npairs = ROOT.TH2F("th2_npairs",
                             f"#splitline{{Number of pairs coincidences between Scifi-emulsion, brick {args.brick}}}{{Step size: {args.step} (cm), threshold: {args.thres:.3f} (cm)}};Emulsion displacement in #it{{x}} (cm);Emulsion displacement in #it{{y}} (cm)",
                             nbinsx, args.xmin-halfstep, args.xmax+halfstep,
                             nbinsy, args.ymin-halfstep, args.ymax+halfstep)

th2_coincidences.GetXaxis().SetNdivisions(505)

# we save the coincidences
nmatches_max = 0
nmatches_max_x = -999.0
nmatches_max_y = -999.0
nmatches_max_pairs = []
npairs_max = 0
npairs_max_x = -999.0
npairs_max_y = -999.0
npairs_max_pairs = []

x = args.xmin
y = args.ymin
print(f"point 28 (initial): {tgr_brick.GetPointX(28):.3f}, {tgr_brick.GetPointY(28):.3f}")
step_counter = 0
while x <= args.xmax:
    while y <= args.ymax:
        step_counter +=1 
        translate_points(points_emu, x_orig_sfi, y_orig_sfi, x, y)
        # count coincidences here
        n, npairs, pairs = how_many_nearby(points_emu, kdtree, args.thres)
        if n > nmatches_max:
            nmatches_max = n
            nmatches_max_x = x
            nmatches_max_y = y
            nmatches_max_pairs = pairs
        if npairs > npairs_max:
            npairs_max = npairs
            npairs_max_x = x
            npairs_max_y = y
            npairs_max_pairs = pairs
        th2_coincidences.Fill(x,y,n)
        th2_npairs.Fill(x,y,npairs)
        # finish counting coincidences
        if x == y: # prints text if in the diagonal
            print(f"translate loop {x:.4f} {y:.4f}. point 28: {tgr_brick.GetPointX(28):.4f}, {tgr_brick.GetPointY(28):.4f}, matches: {n}")
        y = round(y + args.step,5)
    x = round(x + args.step,5)
    y = args.ymin


# fit arguments

if args.brick == 21:
    xminpeak, xmaxpeak = -0.06,  0.00
    yminpeak, ymaxpeak = -0.18, -0.12
elif args.brick == 22:
    xminpeak, xmaxpeak =  0.04,  0.08
    yminpeak, ymaxpeak = -0.25, -0.21
elif args.brick == 23:
    xminpeak, xmaxpeak = -0.22, -0.18
    yminpeak, ymaxpeak = -0.23, -0.18
elif args.brick == 24:
    xminpeak, xmaxpeak = -0.02,  0.02
    yminpeak, ymaxpeak = -0.30, -0.25

if args.fit:
    gaus2d = ROOT.TF2(
        "gaus2d",
        "[0]*exp(-0.5*((x-[1])/[2])^2 - 0.5*((y-[3])/[4])^2 - [5]*((x-[1])/[2])*((y-[3])/[4]))",
        xminpeak, xmaxpeak, yminpeak, ymaxpeak
    )
    gaus2d.SetParameters(120, nmatches_max_x, 0.02, nmatches_max_y, 0.02, 0)
    gaus2d.SetParNames("Amplitude", "MeanX", "SigmaX", "MeanY", "SigmaY", "Correlation")
    
#c.SetLogz()
c.SetLogz(0)
th2_coincidences.Draw("colz")
c.Print(f"{out_pdf}")
c.Clear()
c.SetLogz(1)
th2_coincidences.Draw("colz")
c.Print(f"{out_pdf}")


if args.fit:
    c.Clear()
    c.SetLogz(0)
    th2_coincidences.Draw("colz")
    th2_coincidences.Fit(gaus2d, "R")

    pave = ROOT.TPaveText(0.60, 0.70, 0.85, 0.87, "NDC")
    #pave.SetFillColor(ROOT.kWhite)
    #pave.SetFillStyle(0)
    pave.SetBorderSize(1)
    pave.SetTextAlign(12)
    pave.SetTextSize(0.025)
    pave.AddText(f"#mu_{{x}} = {gaus2d.GetParameter(1):.4f} cm")
    pave.AddText(f"#mu_{{y}} = {gaus2d.GetParameter(3):.4f} cm")
    pave.AddText(f"#sigma_{{x}} = {gaus2d.GetParameter(2):.4f} cm")
    pave.AddText(f"#sigma_{{y}} = {gaus2d.GetParameter(4):.4f} cm")
    #pave.AddText(f"#rho = {gaus2d.GetParameter(5):.3f}")
    pave.Draw()
    
    c.Print(f"{out_pdf}")
    
c.Clear()
c.SetLogz(0)
th2_npairs.Draw("colz")
c.Print(f"{out_pdf}")
c.Clear()
c.SetLogz(1)
th2_npairs.Draw("colz")
c.Print(f"{out_pdf}")
c.Print(f"{out_pdf}]")

print(f"Max number of matches {nmatches_max} at displacement ({nmatches_max_x:.4f}, {nmatches_max_y:.4f})")
print(f"Max number of pairs {npairs_max} at displacement ({npairs_max_x:.4f}, {npairs_max_y:.4f})")
#print(f"matching pairs, {nmatches_max_pairs}")
print(f"step counter: {step_counter}")

def save_matched_trees(ttree_emu, ttree_sfi, pairs, tx, ty, filename):

    outfile = ROOT.TFile.Open(filename, "RECREATE")
    outfile.cd()

    # Make sure all original branches are included
    ttree_emu.SetBranchStatus("*", 1)
    ttree_sfi.SetBranchStatus("*", 1)

    # Clone tree structures, but with zero entries
    ttree_emu_out = ttree_emu.CloneTree(0)
    ttree_sfi_out = ttree_sfi.CloneTree(0)

    # Give them distinct names
    ttree_emu_out.SetName("emu_match")
    ttree_sfi_out.SetName("sfi_match")

    # Additional branches recording the applied translation
    displacement_x = np.array([tx], dtype=np.float64)
    displacement_y = np.array([ty], dtype=np.float64)
    ttree_emu_out.Branch("alignment_dx", displacement_x, "alignment_dx/D")
    ttree_emu_out.Branch("alignment_dy", displacement_y, "alignment_dy/D")
    # emulsion shower in scifi coordinates
    x_sfi = array('f', [0.])
    y_sfi = array('f', [0.])
    ttree_emu_out.Branch("shw_x_end_sfi", x_sfi, "shw_x_end_sfi/F")
    ttree_emu_out.Branch("shw_y_end_sfi", y_sfi, "shw_y_end_sfi/F")

    # Fill both trees using the matching indices
    for i, j in pairs:
        ttree_emu.GetEntry(i)
        ttree_sfi.GetEntry(j)

        # Apply translation to the emulsions in scifi coordinates
        x_sfi[0] = x_orig_sfi[i] + tx
        y_sfi[0] = y_orig_sfi[i] + ty

        ttree_emu_out.Fill()
        ttree_sfi_out.Fill()

    outfile.Write()
    outfile.Close()

    print(f"Saved {len(pairs)} matching pairs to {filename}")

if args.match_tree != "":
    out_filename = f"{args.workdir}/matching/root/{args.match_tree}.root"
    save_matched_trees(
        ttree_emu,
        ttree_scifi,
        npairs_max_pairs,
        npairs_max_x,
        npairs_max_y,
        out_filename
    )
