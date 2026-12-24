module top(input a,input ag,output y,output z);wire n; BUF u1(.A(a),.Y(n)); BUF u2(.A(n),.Y(y)); BUF u3(.A(ag),.Y(z)); endmodule
