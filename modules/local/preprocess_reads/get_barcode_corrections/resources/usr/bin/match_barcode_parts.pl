#!/usr/bin/env perl

## correct multi-part cell barcodes (parts joined with '-', e.g. inDrop CB1-CB2) against one whitelist per part.
## each part is matched exactly, or with 1 mismatch (substitution) like STARsolo CB_UMI_Complex.
## output has the same format as the bowtie2-based single-whitelist correction:
## <observed>\t<observed>\t0 if all parts are on their whitelists,
## <observed>\t<candidate>\t1 for every corrected candidate otherwise; barcodes that cannot be corrected are not listed

use strict;
use warnings;

if (scalar @ARGV < 3) {
	print STDERR "USAGE: ./match_barcode_parts.pl <barcodes_to_correct.fa> <whitelist part 1> <whitelist part 2> [..]\n";
	exit 1;
}

my $barcodes = shift @ARGV;
my @WL;
foreach my $wl (@ARGV) {
	my %h;
	open WL,"gzip -dcf $wl |" or die "$!";
	while (<WL>) {
		my $b = (split /\s+/)[0];
		$h{uc $b} = 1 if (defined $b && $b ne '');
	}
	close WL;
	push @WL, \%h;
}

my $max_candidates = 64;
my ($exact,$corrected,$uncorrectable) = (0) x 3;

open BC,"<",$barcodes or die "$!";
while (<BC>) {
	next if (m/^>/);
	chomp;
	my $obs = $_;
	my @parts = split /-/,$obs;
	if (scalar @parts != scalar @WL) {
		$uncorrectable++;
		next;
	}
	my @options;
	my $all_exact = 1;
	for (my $i = 0; $i < scalar @parts; $i++) {
		if (defined $WL[$i]->{$parts[$i]}) {
			push @options, [$parts[$i]];
		} else {
			$all_exact = 0;
			push @options, one_mismatch($parts[$i],$WL[$i]);
		}
	}
	if ($all_exact) {
		print "$obs\t$obs\t0\n";
		$exact++;
		next;
	}
	my @candidates = ('');
	foreach my $opt (@options) {
		@candidates = map { my $c = $_; map { ($c eq '') ? $_ : "$c-$_" } @$opt } @candidates;
		last if (scalar @candidates == 0 || scalar @candidates > $max_candidates);
	}
	if (scalar @candidates == 0 || scalar @candidates > $max_candidates) {
		$uncorrectable++;
		next;
	}
	print "$obs\t$_\t1\n" foreach (@candidates);
	$corrected++;
}
close BC;

print STDERR "match_barcode_parts.pl: ".scalar(@WL)."-part barcodes: $exact on the whitelists, $corrected correctable, $uncorrectable not correctable\n";

sub one_mismatch {
	my ($seq,$wl) = @_;
	my @hits;
	for (my $p = 0; $p < length $seq; $p++) {
		foreach my $base (qw(A C G T)) {
			next if (substr($seq,$p,1) eq $base);
			my $mut = $seq;
			substr($mut,$p,1) = $base;
			push @hits, $mut if (defined $wl->{$mut});
		}
	}
	return \@hits;
}
