# Tag order also fixes the walk production order.
systems="26_40 26_30 26_20 74_40 114_30 74_30 74_37 114_40 74_20 114_37 74_34 114_20 74_25 114_34 114_25"
old="star74 panel26_20 fresh26 panel74_20 panel42_20 panel42_30 compact74 direct74 panel26_30"
matched=""
for item in $systems; do matched="$matched bare$item"; done
extended="$matched star74 fresh26 panel42_30 panel74_20"
testset="58_20 58_40 90_20 90_40 98_20 98_40 58_34 90_34 98_34"
