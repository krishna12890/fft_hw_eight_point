`timescale 1ns/1ps

// Feeds the quantized two-tone frame and checks the 5 RFFT bins against
// the Python golden model (runs/python/fft_py_out.txt values).
module tb_datapath;

    reg clk = 1'b0;
    always #5 clk = ~clk;
    reg rst;

    reg in_valid;
    reg signed [11:0] x0, x1, x2, x3, x4, x5, x6, x7;
    wire out_valid;
    wire signed [15:0] X0_re, X1_re, X1_im, X2_re, X2_im, X3_re, X3_im, X4_re;

    fft8_datapath dut (
        .clk(clk), .rst(rst), .in_valid(in_valid),
        .x0(x0), .x1(x1), .x2(x2), .x3(x3),
        .x4(x4), .x5(x5), .x6(x6), .x7(x7),
        .out_valid(out_valid),
        .X0_re(X0_re), .X1_re(X1_re), .X1_im(X1_im),
        .X2_re(X2_re), .X2_im(X2_im),
        .X3_re(X3_re), .X3_im(X3_im), .X4_re(X4_re)
    );

    integer fh, errors;

    task check(input [8*4:1] name,
               input signed [15:0] got, input signed [15:0] exp);
        begin
            if (got !== exp) begin
                $display("FAIL %0s: got %0d expected %0d", name, got, exp);
                errors = errors + 1;
            end
        end
    endtask

    initial begin
        $dumpfile("fft8.vcd");
        $dumpvars(0, tb_datapath);
        errors = 0;

        rst = 1'b1; in_valid = 1'b0;
        {x0,x1,x2,x3,x4,x5,x6,x7} = 0;
        repeat (3) @(posedge clk);
        rst = 1'b0;
        @(posedge clk);

        // x[n] = 0.9*sin(2*pi*n/8) + 0.5*cos(2*pi*3n/8), np.round quantized
        x0 <=  12'sd1024;  x1 <=  12'sd579;
        x2 <=  12'sd1843;  x3 <=  12'sd2027;
        x4 <= -12'sd1024;  x5 <= -12'sd579;
        x6 <= -12'sd1843;  x7 <= -12'sd2027;
        in_valid <= 1'b1;
        @(posedge clk);
        in_valid <= 1'b0;

        wait (out_valid);
        @(negedge clk);

        check("X0re", X0_re, 16'sd0);
        check("X1re", X1_re, 16'sd0);
        check("X1im", X1_im, -16'sd14744);
        check("X2re", X2_re, 16'sd0);
        check("X2im", X2_im, 16'sd0);
        check("X3re", X3_re, 16'sd8192);
        check("X3im", X3_im, 16'sd0);
        check("X4re", X4_re, 16'sd0);

        fh = $fopen("fft_out.txt", "w");
        $fwrite(fh, "0 %0d 0\n",   X0_re);
        $fwrite(fh, "1 %0d %0d\n", X1_re, X1_im);
        $fwrite(fh, "2 %0d %0d\n", X2_re, X2_im);
        $fwrite(fh, "3 %0d %0d\n", X3_re, X3_im);
        $fwrite(fh, "4 %0d 0\n",   X4_re);
        $fclose(fh);

        if (errors == 0) $display("PASS: all 5 bins bit-exact vs Python model");
        else             $display("FAIL: %0d mismatches", errors);
        $finish;
    end

endmodule
