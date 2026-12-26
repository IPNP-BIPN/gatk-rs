/*
 * What an expression over a record or a genotype answers, taken from the reference's own tools.
 *
 * VariantFiltration and SelectVariants evaluate JEXL over a VariantContext whose names answer with
 * the types htsjdk holds, not with texts alone, and treat the engine's exceptions differently:
 * SelectVariants makes a user error of them, VariantFiltration has set the engine to be silent, so
 * they are logged and the expression counts as a missing value. What JEXL does not wrap (a class
 * cast, a number that does not parse, a null in `sizeOf`) ends both.
 *
 * Each expression is run five ways over the same records:
 *
 *   s  SelectVariants --select
 *   t  SelectVariants --select-genotype
 *   u  SelectVariants --sample-name A --select, where AN, AC, AF and DP have been recounted
 *   f  VariantFiltration --filter-expression
 *   g  VariantFiltration --genotype-filter-expression
 *
 * and a few again over the same records as a BCF, with a b before the letter. VariantEval (v) stratifies
 * by some, over inputs that have names, and its whole report is the answer. Elsewhere
 * the answer is a digit for each record (1: kept), the filters of each record or genotype, or
 * the exception. Then some command lines with several expressions, which are evaluated
 * in the order of a HashMap of their names.
 *
 * SelectVariants comes first: the engine is one for the thread, and VariantFiltration silences it.
 *
 * Usage: JexlVariantsDump
 */
import org.broadinstitute.hellbender.cmdline.CommandLineProgram;
import org.broadinstitute.hellbender.tools.walkers.filters.VariantFiltration;
import org.broadinstitute.hellbender.tools.walkers.variantutils.SelectVariants;

import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.List;

public class JexlVariantsDump {

    static final String RECORDS = """
            ##fileformat=VCFv4.2
            ##FILTER=<ID=old,Description="o">
            ##INFO=<ID=DP,Number=1,Type=Integer,Description="d">
            ##INFO=<ID=QD,Number=1,Type=Float,Description="q">
            ##INFO=<ID=FS,Number=1,Type=Float,Description="f">
            ##INFO=<ID=NC,Number=1,Type=Integer,Description="n">
            ##INFO=<ID=TX,Number=1,Type=String,Description="t">
            ##INFO=<ID=FL,Number=0,Type=Flag,Description="fl">
            ##FORMAT=<ID=GT,Number=1,Type=String,Description="g">
            ##FORMAT=<ID=DP,Number=1,Type=Integer,Description="d">
            ##FORMAT=<ID=GQ,Number=1,Type=Integer,Description="q">
            ##contig=<ID=chr20,length=64444167>
            ##FILTER=<ID=low,Description="l">
            ##INFO=<ID=An.Score,Number=1,Type=Float,Description="x">
            ##INFO=<ID=AC,Number=A,Type=Integer,Description="x">
            ##INFO=<ID=AF,Number=A,Type=Float,Description="x">
            ##INFO=<ID=AN,Number=1,Type=Integer,Description="x">
            ##FORMAT=<ID=AD,Number=R,Type=Integer,Description="x">
            ##FORMAT=<ID=PL,Number=G,Type=Integer,Description="x">
            ##FORMAT=<ID=FT,Number=.,Type=String,Description="x">
            ##FORMAT=<ID=PGT,Number=1,Type=String,Description="x">
            #CHROM	POS	ID	REF	ALT	QUAL	FILTER	INFO	FORMAT	A	B
            chr20	1000	.	AT	GC	79.79	old	DP=52;QD=10.76;AC=2;AF=0.942;AN=4;TX=x;FL	GT:GQ:DP:FT:PGT	0|1:.:.:low:0|1	0/1:23:.:low:0|1
            chr20	1050	.	A	ATG	53.93	old	DP=39;QD=26.28;AC=2;AF=0.205;AN=4;TX=x;An.Score=1	GT:GQ:DP:AD:PL:PGT	0/1:2:.:8,2:30,60,60:.	0/1:39:44:5,15:0,30,0:.
            chr20	1100	rs2	A	.	.	old	DP=42;QD=25.24;TX=12	GT:GQ:DP:AD:PL:PGT	0|0:.:59:16:60:.	0/0:4:.:16:30:.
            chr20	1150	rs3	A	C,ATT	31.92	old;low	DP=24;QD=5.32;AC=0,2;AF=0.149,0.689;AN=4;TX=12;FL;An.Score=3	GT:GQ:DP:AD:PL:PGT	0/2:10:.:26,8,14:0,0,60,0,30,30:0|1	2|2:80:.:1,27,13:0,30,60,0,60,30:.
            chr20	1200	rs4	AT	A	75.33	old	DP=12;QD=11.31;AC=2;AF=0.960;AN=4;TX=x	GT:GQ:DP:PGT	1|1:11:17:.	./.:33:.:.
            chr20	1250	.	AT	GC	.	.	DP=46;QD=10.37;AC=1;AF=0.350;AN=4;TX=abc;An.Score=5	GT:GQ:DP:AD:PL:FT:PGT	1/1:.:.:11,29:30,60,0:.:0|1	1/1:.:.:18,14:0,60,0:PASS:.
            chr20	1300	.	A	C,ATT	.	old	DP=16;QD=14.48;AC=2,0;AF=0.415,0.351;AN=4;TX=x;FL	GT:GQ:DP:AD:PL:PGT	0|2:30:0:13,27,3:30,0,60,60,30,0:.	1/2:16:26:19,12,18:0,0,60,0,30,60:.
            chr20	1350	rs7	A	.	.	old;low	DP=32;QD=12.95;TX=abc;An.Score=0	GT:GQ:DP:AD:PL:PGT	./.:90:.:19:60:.	0/0:40:31:.:0:0|1
            chr20	1400	.	A	C	30.19	.	DP=35;QD=15.98;AC=1;AF=0.243;AN=4;TX=12	GT:GQ:DP:PGT	./.:.:46:0|1	0/1:68:39:0|1
            chr20	1450	rs9	A	*,C	.	.	DP=17;QD=0.44;AC=1,2;AF=0.576,0.708;AN=4;TX=x;FL;An.Score=2	GT:GQ:DP:AD:PL:PGT	./.:60:.:26,24,2:0,60,30,60,30,60:.	./.:88:.:13,18,17:30,0,0,60,0,30:0|1
            chr20	1500	rs10	A	C,T	.	old	DP=19;QD=18.44;AC=0,2;AF=0.895,0.994;AN=4;TX=x	GT:GQ:DP:AD:PL:FT:PGT	0|1:.:.:1,17,3:60,0,30,0,60,60:PASS:.	0/2:.:20:15,11,20:60,30,0,60,60,60:low;old:0|1
            chr20	1550	rs11	AT	GC	.	old;low	DP=38;QD=29.25;AC=0;AF=0.864;AN=4;TX=12;An.Score=4	GT:GQ:DP:AD:PL:PGT	0|1:.:41:.:0,60,60:0|1	./.:.:.:17,23:30,60,0:0|1
            chr20	1600	.	A	C,ATT	39.97	old;low	DP=58;QD=7.05;AC=1,2;AF=0.705,0.796;AN=4;TX=12;FL	GT:GQ:DP:PGT	0/2:82:51:0|1	0/0:62:42:0|1
            chr20	1650	rs13	AT	A	.	old;low	DP=40;QD=7.62;AC=1;AF=0.818;AN=4;TX=12;An.Score=6	GT:GQ:DP:AD:PL:PGT	./.:4:59:22,0:30,0,0:.	0|1:.:.:21,2:30,60,30:0|1
            chr20	1700	.	AT	A	.	PASS	DP=54;QD=7.22;AC=2;AF=0.209;AN=4;TX=abc	GT:GQ:DP:AD:PL:PGT	1/1:.:28:1,17:60,30,0:0|1	./.:.:.:.:30,30,30:0|1
            chr20	1750	rs15	A	*,C	.	old	DP=45;QD=12.07;AC=2,0;AF=0.084,0.314;AN=4;TX=abc;FL;An.Score=1	GT:GQ:DP:AD:PL:FT:PGT	0|2:.:.:17,11,15:60,30,60,60,0,60:PASS:.	1|2:.:8:24,8,26:30,0,0,60,0,30:low:0|1
            chr20	1800	.	A	C	.	.	DP=36;QD=21.02;AC=0;AF=0.704;AN=4;TX=12	GT:GQ:DP:PGT	0/1:53:.:0|1	0/1:13:.:.
            chr20	1850	.	A	C,T	.	.	DP=8;QD=29.09;AC=1,1;AF=0.860,0.949;AN=4;TX=x;An.Score=3	GT:GQ:DP:AD:PL:PGT	./.:16:12:11,0,5:60,0,30,60,60,0:.	1/1:42:.:14,19,13:60,30,30,60,0,0:.
            chr20	1900	.	A	ATG	.	.	DP=35;QD=21.15;AC=1;AF=0.393;AN=4;TX=abc;FL	GT:GQ:DP:AD:PL:PGT	0|1:38:.:.:60,30,30:0|1	./.:.:.:24,22:0,30,30:0|1
            chr20	1950	rs19	A	*,C	.	old;low	DP=43;QD=17.60;AC=0,1;AF=0.022,0.678;AN=4;TX=x;An.Score=5	GT:GQ:DP:AD:PL:PGT	./.:64:34:18,29,29:60,0,60,0,30,30:0|1	1/1:.:49:24,22,13:0,30,60,0,0,0:.
            chr20	2000	.	A	*,C	.	old	DP=10;QD=26.88;AC=0,1;AF=0.975,0.544;AN=4;TX=12	GT:GQ:DP:FT:PGT	./.:.:.:PASS:0|1	1/1:.:.:.:.
            chr20	2050	.	A	.	.	.	DP=22;QD=2.53;TX=12;FL;An.Score=0	GT:GQ:DP:AD:PL:PGT	0/0:.:.:6:60:.	./.:.:.:14:0:0|1
            chr20	2100	rs22	A	C,T	.	.	DP=26;QD=4.56;AC=2,0;AF=0.575,0.441;AN=4;TX=12	GT:GQ:DP:AD:PL:PGT	0/2:.:.:.:0,30,60,30,30,0:.	0/2:63:.:.:30,30,60,0,30,30:.
            chr20	2150	rs23	AT	GC	.	old	DP=31;QD=10.11;AC=0;AF=0.519;AN=4;TX=abc;An.Score=2	GT:GQ:DP:AD:PL:PGT	0|1:.:9:3,17:60,30,0:.	0/1:.:.:17,14:60,0,0:0|1
            """;

    static final String EXPRESSIONS = """
            QD < 2.0 or FS > 60.0
            QD < 2.0 || FS > 60.0
            QD lt 2.0 and FS gt 20.0
            not (QD < 2.0)
            !(DP > 20)
            NC % 2 == 1
            NC mod 2 == 0
            NC % 3 == 2
            NC % -3 == 2
            DP / 0 == 1
            NC div 2 == 1
            TX
            !TX
            TX == 'true'
            TX =~ '[0-9]+'
            TX !~ 'a.*'
            TX =~ ['12','abc']
            FL
            QUAL > 30.0
            QUAL > 30 and DP > 10
            QUAL
            QUAL + 1 > 50
            -QUAL < -50
            -DP < 5
            DP > 1 > 0
            DP == 5 == true
            QD > 5 ? DP > 10 : DP > 40
            QD ?: FS
            size(TX) == 2
            empty(TX)
            DP & 1
            (DP & 1) == 1
            DP + 1
            DP + NC > 10
            QD > 10.0; DP > 1
            DP > 1e1
            DP in [5]
            vc.isSNP()
            vc.getType() == 'SNP'
            CHROM == 'chr20' and POS > 5000
            FILTER == 'PASS'
            homRefCount > 0
            isHet == 1
            DP = 5
            QD > '5'
            XX == null
            XX > 1 or DP > 30
            DP > 30 or XX > 1
            QD < 2.0 or
            QD < 2.0 or or FS > 1
            QD << 3
            null
            true
            1
            AC > 1
            TYPE == 'SNP'
            TYPE == 'INDEL' and DP > 10
            hetCount > 0
            homVarCount == 2
            homRefCount == 1 or hetCount == 1
            N_ALLELES == 2
            QD > 5
            QD > 20 or DP > 1000
            old
            old == 1
            size(ALLELES) == 2
            ALLELES
            FL and DP > 5
            FL == true
            FL == 'true'
            not FL
            vc.isIndel()
            vc.isBiallelic()
            vc.isFiltered()
            vc.isNotFiltered() and DP > 5
            vc.getNAlleles() == 2
            vc.getStart() > 5000
            vc.getEnd() > 5000
            vc.getHetCount() == 1
            vc.getHomRefCount() == 1
            vc.getHomVarCount() == 1
            vc.getNoCallCount() == 1
            vc.getCalledChrCount() == 4
            vc.getNSamples() == 2
            vc.isPolymorphicInSamples()
            vc.isMonomorphicInSamples()
            vc.isVariant()
            vc.isMNP()
            vc.isSymbolic()
            vc.isMixed()
            vc.isSimpleInsertion()
            vc.isSimpleDeletion()
            vc.isSimpleIndel()
            vc.isComplexIndel()
            vc.isPointEvent()
            vc.hasAttribute('DP')
            vc.getAttribute('DP')
            vc.getAttribute('DP') > 20
            vc.getAttributeAsInt('DP', 0) > 20
            vc.getAttributeAsDouble('QD', 0.0) > 5
            vc.getAttributeAsString('TX', 'x') == 'abc'
            vc.getPhredScaledQual() > 50
            vc.hasLog10PError()
            vc.getContig() == 'chr20'
            vc.getID() == '.'
            vc.hasID()
            vc.getGenotype('A').isHet()
            vc.getGenotype('A').isHet() and vc.getGenotype('B').isHomRef()
            vc.getGenotype('A').getGQ() > 50
            vc.getGenotype('A').getDP() > 20
            vc.getGenotype('Z').isHet()
            vc.getGenotype(0).isHet()
            vc.getGenotype('A').getType() == 'HET'
            vc.getGenotype('A').getGenotypeString() == 'A/A'
            vc.getType()
            vc.getType() == 'INDEL'
            vc.getType().toString() == 'SNP'
            vc.getReference().length() > 1
            vc.getReference().length()
            vc.getAlternateAllele(0).length() > 1
            vc.getMaxPloidy(2) == 2
            vc.nope()
            vc.isSNP
            vc.type == 'SNP'
            vc.start > 5000
            vc
            vc.getAttribute('ZZ') == null
            vc.getGenotypes()
            g.isHet()
            g.getGQ() > 50
            g.isHet() and QD > 5.0
            g.getDP() > 10 and vc.isSNP()
            g
            AD
            PL
            GT == 'A/C'
            GQ > 50 and isHet == 1
            isHomVar == '1'
            FT == 'PASS'
            DP > 10.5
            vc.isFullyDecoded()
            POS % 100 == 0
            QUAL == null
            CHROM =~ 'chr.*'
            vc.getGenotype('A').getAD().0 > 10
            vc.getGenotype('A').getAD().1 > vc.getGenotype('A').getAD().0
            vc.getGenotype('A').getAD()[1] > 10
            vc.getGenotype('A').getAD()
            vc.getGenotype('A').getPL().0 == 0
            vc.getGenotype('A').getAD().7 > 10
            vc.getGenotype('A').hasAD()
            vc.getGenotype('A').hasGQ() and vc.getGenotype('A').hasDP()
            vc.getGenotype('A').getPloidy() == 2
            vc.getGenotype('A').isPhased()
            vc.getGenotype('A').getSampleName() == 'A'
            vc.getGenotype('A').getAnyAttribute('DP') > 10
            vc.getGenotype('A').getExtendedAttribute('ZZ', 'x') == 'x'
            vc.getGenotype('A').getFilters() == null
            vc.getGenotype('A').isFiltered()
            vc.getGenotype('A').getAlleles().size() == 2
            vc.getGenotype('A').getAllele(0).isReference()
            vc.getGenotype('A').sampleName == 'A'
            vc.getAlternateAlleles().size() == 1
            vc.getAlleles().size() == 2
            vc.getAttribute('FL')
            vc.getAttributeAsBoolean('FL', false)
            vc.getAttributeAsInt('TX', 0) > 1
            vc.getAttributeAsDouble('DP', 0) > 20
            vc.getAttributeAsInt('DP', 0.5) > 20
            vc.getFilters().contains('old')
            vc.getFilters().size() > 0
            vc.getFilters()
            vc.getReference().getBaseString() == 'A'
            vc.getReference() == 'A*'
            vc.getAltAlleleWithHighestAlleleCount().length() > 1
            vc.isStructuralIndel()
            vc.isSymbolicOrSV()
            vc.hasGenotypes() and vc.hasGenotype('A')
            vc.getAttribute('TX').length() == 3
            vc.getAttribute('ZZ').length() == 3
            vc.getAttribute('ZZ', 3) == 3
            vc.getLog10PError() < -5
            vc.filtersWereApplied()
            vc.getIndelLengths().size() == 1
            vc.getIndelLengths().0 > 0
            vc.getLengthOnReference() > 1
            ALLELES.size() == 2
            ALLELES == '[A*, C]'
            CHROM.startsWith('chr')
            QUAL > 50 and vc.getGenotype('B').isHomVar()
            hetCount
            size(vc)
            empty(vc)
            vc == null
            vc.getType() > 1
            vc.getType() + 'x' == 'SNPx'
            -vc.getNAlleles() < 0
            vc.getGenotypes().size() == 2
            vc.getSampleNames().contains('A')
            vc.getGenotype('A').getGenotypeString(false) == 'A*/A*'
            vc.getGenotype('A').countAllele(vc.getReference()) == 2
            vc.getSource()
            vc.getGenotype('A') == null
            vc.getGenotype('Z') == null
            vc.getGenotype('A')
            AF > 0
            AF > 0.3
            AC > 0
            AN == 2
            AF
            AC
            DP
            DP > 5
            AF == 0.5
            AC == 1 and AN == 2
            vc.getAttributeAsInt('AC', 0) > 0
            hetCount == 1 and AF > 0.4
            vc.getNSamples() == 1
            An.Score > 2
            An.Score > 2 and DP > 5
            empty(An.Score)
            An.Score ?: 9 == 9
            vc.nothing ?: 9 == 9
            (vc.nothing ?: 9) == 9
            vc.genotype.nobody ?: 9 == 9
            vc.allele.A ?: 9 == 9
            vc.allele.nothing == null
            vc.allele.nothing ?: 9 == 9
            vc.getAttributeAsList('AF').size() > 0
            vc.getAllele('A').isReference() || true
            (An.Score ?: 9) == 9
            (An.Zed ?: 9) == 9
            An.Zed > 2
            An.DP > 20
            An.0 == 0
            An.0
            An.Score.length() == 1
            ZZ[0]
            ZZ[0] == null
            AF[0] > 0.1
            AF.0 > 0.1
            AF[1] > 0.1
            AF.1 > 0.1
            size(AF) == 2
            AF.size() == 2
            vc.alleles[0] == 'A*'
            vc.alleles[0].length() == 1
            vc.alleles['x']
            vc.alleles[0+1]
            (AF)[0] > 0.1
            vc.isSnp()
            vc.nope.x
            vc.snp
            vc.genotype
            QUAL.0
            DP.0
            TX.length() > 1
            vc.NO_LOG10_PERROR == 1
            GQ = 5
            size(TX) == 3
            vc.getAlleles()[0] == 'A*'
            vc.getFilters().contains('low') or vc.isFiltered() and vc.getFilters().size() == 1
            vc.getSampleNames().size() == 2
            vc.getChr() == 'chr20'
            vc.nope[0]
            An.Score[0]
            vc.alleles.0.length() == 1
            vc.alleles.0.0
            vc[0]
            vc.indelLengths
            vc.indelLengths == 1
            vc.getSampleNames()
            vc.getAlternateAlleles().0.isSymbolic()
            vc.getAlternateAlleles().0.length() > 1
            vc.getGenotype('A').countAllele(vc.getAlternateAllele(0)) == 1
            vc.getGenotype('A').getGenotypeString(true) == 'A/A'
            vc.getAltAlleleWithHighestAlleleCount().getBaseString() == 'C'
            vc.getAttributeAsString('DP', 5) == '20'
            vc.getAttributeAsDouble('DP', 'x') > 5
            vc.getAttributeAsBoolean('FL', 0)
            size(DP) == 1
            size(QUAL) > 1
            TX.foo
            AF.foo
            AF.0.foo
            vc.getGenotype('A').getAD().size() == 2
            vc.getGenotype('A').getAD().5 == 2
            vc.getGenotype('A').0
            ZZ.size() == 1
            'NaN' < 2.0
            'NaN' + 1.0 > 2.0
            'Infinity' < 2.0
            'Infinity' + 1.0 > 2.0
            '-Infinity' < 2.0
            '-Infinity' + 1.0 > 2.0
            '+NaN' < 2.0
            '+NaN' + 1.0 > 2.0
            '1d' < 2.0
            '1d' + 1.0 > 2.0
            '1.5f' < 2.0
            '1.5f' + 1.0 > 2.0
            '0x1p3' < 2.0
            '0x1p3' + 1.0 > 2.0
            ' 2 ' < 2.0
            ' 2 ' + 1.0 > 2.0
            'nan' < 2.0
            'nan' + 1.0 > 2.0
            'inf' < 2.0
            'inf' + 1.0 > 2.0
            '1e' < 2.0
            '1e' + 1.0 > 2.0
            vc.getSource() == 'Unknown'
            vc.getSource() == null
            vc.getSource().length() == 7
            vc.source == 'Unknown'
            vc.source
            vc.genotype.A.isHet()
            vc.genotype.A
            vc.genotype.A.GQ > 5
            vc.genotype.A.sampleName == 'A'
            vc.genotype.A.AD.0 > 10
            vc.genotype.A.extendedAttribute.PGT == '0|1'
            vc.genotype.Z == null
            vc.genotype.Z.isHet()
            vc.genotype.0.isHet()
            vc.genotype.7.isHet()
            vc.genotype['A'].isHet()
            vc.genotype[1].isHet()
            vc.genotype[1.5].isHet()
            vc.genotype == null
            vc.genotype == 'A'
            vc.genotype.isHet()
            size(vc.genotype)
            empty(vc.genotype)
            vc.attribute.QD > 5.0
            vc.attribute.ZZ == null
            vc.attribute.DP
            vc.attribute.0 == null
            vc.attribute.An.Score > 2
            vc.alternateAllele.0.length() == 1
            vc.alternateAllele.A
            vc.alternateAllele.5.length() == 1
            vc.allele.A.isReference()
            vc.allele.G == null
            vc.maxPloidy.2 == 2
            vc.maxPloidy.x == 2
            vc.attributeAsInt.DP > 5
            vc.attributeAsList.AF.size() == 2
            g.anyAttribute.DP > 5
            g.allele.0.isReference()
            g.extendedAttribute.PGT == '0|1'
            g.genotype.A
            vc.genotype.get('A').isHet()
            vc.genotype.get('A')
            vc.genotype.get(0).isHet()
            vc.genotype.get('Z') == null
            vc.genotype.set('A', 1)
            vc.genotype.nope('A')
            vc.allele.0
            vc.allele[0].isReference()
            vc.allele.0 == null
            vc.getGenotype('A').allele.0.isReference()
            vc.getGenotype('A').allele.A
            vc.getGenotype('A').allele['A'] == null
            """;

    /** What is asked of the records of a BCF, whose codec has no name. */
    static final List<String> OF_A_BCF = List.of("vc.getSource() == null", "vc.getSource() == 'Unknown'",
            "vc.getSource()", "vc.source.length() == 7", "vc.source ?: 'x' == 'x'", "vc.genotype.A.isHet()",
            "vc.attribute.QD > 5.0", "vc.attribute.DP > 20");

    /** What VariantEval's JexlExpression stratifies by. */
    static final List<String> OF_AN_EVAL = List.of("vc.getSource() == 'Unknown'", "vc.getSource() == 'eval'",
            "vc.getSource() == 'foo'", "vc.getSource() == 'bar'", "vc.getSource() == null",
            "vc.getSource().endsWith('/in.vcf')", "vc.getSource().startsWith('/')", "vc.genotype.A.isHet()");

    public static void main(final String[] args) throws Exception {
        final Path input = Files.createTempDirectory("jexl-variants").resolve("in.vcf");
        Files.writeString(input, RECORDS, StandardCharsets.UTF_8);
        System.out.println("# JexlVariantsDump: expressions over records, from the reference");
        System.out.println("input\t" + ReferenceQueryDump.escape(RECORDS));
        final Path bcf = input.resolveSibling("in.bcf");
        // Without its command line, which names the temporary folder of the run.
        new SelectVariants().instanceMain(new String[] {
                "-V", input.toString(), "-O", bcf.toString(), "--add-output-vcf-command-line", "false"});
        System.out.println("bcf\t" + java.util.Base64.getEncoder().encodeToString(Files.readAllBytes(bcf)));
        evals(input);
        for (final String expression : OF_A_BCF) {
            run("bs", expression, bcf, "SelectVariants", "--select", expression);
            run("bt", expression, bcf, "SelectVariants", "--select-genotype", expression);
            run("bu", expression, bcf, "SelectVariants", "--sample-name", "A", "--select", expression);
        }

        for (final String expression : EXPRESSIONS.split("\n")) {
            run("s", expression, input, "SelectVariants", "--select", expression);
            run("t", expression, input, "SelectVariants", "--select-genotype", expression);
            run("u", expression, input, "SelectVariants", "--sample-name", "A", "--select", expression);
        }
        several(input, "SelectVariants", "--select", "AF > 1", "--select", "DP > 5");
        several(input, "SelectVariants", "--select", "DP > 5", "--select", "AF > 1");
        several(input, "SelectVariants", "--select", "DP > 500", "--select", "AF > 1", "--select", "QD > 1");
        several(input, "SelectVariants", "--select", "(", "--select", "and");
        for (final String expression : EXPRESSIONS.split("\n")) {
            run("f", expression, input, "VariantFiltration", "--filter-name", "F", "--filter-expression", expression);
            run("g", expression, input, "VariantFiltration", "--genotype-filter-name", "F",
                    "--genotype-filter-expression", expression);
        }
        for (final String expression : OF_A_BCF) {
            run("bf", expression, bcf, "VariantFiltration", "--filter-name", "F", "--filter-expression", expression);
            run("bg", expression, bcf, "VariantFiltration", "--genotype-filter-name", "F",
                    "--genotype-filter-expression", expression);
        }
        several(input, "VariantFiltration", "--filter-name", "A", "--filter-expression", "AF > 'x'", "--filter-name", "B", "--filter-expression", "QD > 1");
        several(input, "VariantFiltration", "--filter-name", "B", "--filter-expression", "QD > 1", "--filter-name", "A", "--filter-expression", "TX");
        several(input, "VariantFiltration", "--filter-name", "zed", "--filter-expression", "DP", "--filter-name", "alpha", "--filter-expression", "QD > 1", "--filter-name", "m", "--filter-expression", "TX");
        several(input, "VariantFiltration", "--genotype-filter-name", "zed", "--genotype-filter-expression", "DP > 5", "--genotype-filter-name", "alpha", "--genotype-filter-expression", "isHet == 1");
        several(input, "VariantFiltration", "--filter-name", "A", "--filter-expression", "and", "--filter-name", "B", "--filter-expression", "((");
        several(input, "VariantFiltration", "--filter-name", "B", "--filter-expression", "and", "--filter-name", "A", "--filter-expression", "((");
    }

    /** VariantEval, whose inputs give their names to their records: the whole report. */
    static void evals(final Path input) throws Exception {
        final Path directory = input.getParent();
        Files.copy(input, directory.resolve("in2.vcf"));
        Files.writeString(directory.resolve("ref.fasta"), ">chr20\n" + "A".repeat(3000) + "\n");
        Files.writeString(directory.resolve("ref.fasta.fai"), "chr20\t3000\t7\t3000\t3001\n");
        Files.writeString(directory.resolve("ref.dict"), "@HD\tVN:1.6\n@SQ\tSN:chr20\tLN:3000\n");
        eval(directory, "--eval in.vcf");
        eval(directory, "--eval:foo in.vcf");
        eval(directory, "--eval:foo in.vcf --eval:bar in2.vcf");
        eval(directory, "--eval:foo in.vcf --eval:bar in2.vcf --merge-evals");
        eval(directory, "--eval:foo in.vcf -ST Sample");
        eval(directory, "--eval in.bcf");
        eval(directory, "--eval:foo in.bcf");
        eval(directory, "--eval:foo in.vcf --eval:bar in.bcf");
        eval(directory, "--eval:foo in.vcf --comparison:bar in.bcf");
        eval(directory, "--eval:foo in.vcf --comparison:bar in2.vcf");
        eval(directory, "--eval:foo in.bcf --comparison:bar in2.vcf");
    }

    static void eval(final Path directory, final String line) throws Exception {
        final Path output = directory.resolve("report");
        Files.deleteIfExists(output);
        final List<String> all = new ArrayList<>(List.of("-R", directory.resolve("ref.fasta").toString(),
                "-O", output.toString(), "--disable-sequence-dictionary-validation", "-no-ev", "-no-st",
                "-EV", "CountVariants", "-EV", "CompOverlap", "-ST", "JexlExpression", "-ST", "EvalFeatureInput"));
        for (final String word : line.split(" ")) {
            all.add(word.startsWith("in") ? directory.resolve(word).toString() : word);
        }
        for (int i = 0; i < OF_AN_EVAL.size(); i++) {
            all.addAll(List.of("--selectNames", "s" + i, "--selectExps", OF_AN_EVAL.get(i)));
        }
        String answer;
        try {
            new org.broadinstitute.hellbender.tools.walkers.varianteval.VariantEval()
                    .instanceMain(all.toArray(new String[0]));
            answer = ReferenceQueryDump.escape(Files.readString(output, StandardCharsets.ISO_8859_1));
        } catch (final Exception e) {
            answer = "E:" + e.getClass().getName() + ":" + ReferenceQueryDump.escape(
                    String.valueOf(e.getMessage()).replace(directory.toString(), "<dir>"));
        }
        System.out.println("v\t" + line + "\t" + answer);
    }

    static void several(final Path input, final String... arguments) throws Exception {
        run("several", String.join(" | ", arguments), input, arguments);
    }

    static void run(final String kind, final String label, final Path input,
                    final String... arguments) throws Exception {
        final Path output = input.resolveSibling("out.vcf");
        Files.deleteIfExists(output);
        final List<String> all = new ArrayList<>(List.of("-V", input.toString(), "-O", output.toString()));
        all.addAll(List.of(arguments).subList(1, arguments.length));
        final boolean select = arguments[0].equals("SelectVariants");
        final CommandLineProgram tool = select ? new SelectVariants() : new VariantFiltration();
        String answer;
        try {
            tool.instanceMain(all.toArray(new String[0]));
            answer = select ? kept(output) : filtered(output, kind.endsWith("g"));
        } catch (final Exception e) {
            answer = "E:" + e.getClass().getName() + ":" + ReferenceQueryDump.escape(String.valueOf(e.getMessage()));
        }
        System.out.println(kind + "\t" + label + "\t" + answer);
    }

    static List<String[]> records(final String text) {
        return text.lines().filter(line -> !line.startsWith("#")).map(line -> line.split("\t")).toList();
    }

    static String kept(final Path output) throws Exception {
        final List<String> kept = records(Files.readString(output, StandardCharsets.ISO_8859_1)).stream().map(fields -> fields[1]).toList();
        final StringBuilder answer = new StringBuilder();
        for (final String[] fields : records(RECORDS)) {
            answer.append(kept.contains(fields[1]) ? '1' : '0');
        }
        return answer.toString();
    }

    /** The filters of each record, or of each genotype, or a dot where there are none. */
    static String filtered(final Path output, final boolean genotypes) throws Exception {
        final StringBuilder answer = new StringBuilder();
        for (final String[] fields : records(Files.readString(output, StandardCharsets.ISO_8859_1))) {
            if (!genotypes) {
                answer.append(fields[6]).append(' ');
                continue;
            }
            final int place = List.of(fields[8].split(":")).indexOf("FT");
            for (int i = 9; i < fields.length; i++) {
                final String[] values = fields[i].split(":");
                answer.append(place >= 0 && place < values.length ? values[place] : ".").append(' ');
            }
        }
        return answer.toString().trim();
    }
}
