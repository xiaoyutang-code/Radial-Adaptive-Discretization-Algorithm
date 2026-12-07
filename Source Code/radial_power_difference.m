function difference = radial_power_difference(bottom,top,R,power)
%RADIAL_POWER_DIFFERENCE Stable ((R+top)/R)^p-((R+bottom)/R)^p. 
     
difference = exp(power.*log1p(bottom./R)) .* expm1(power.*log1p((top-bottom)./(R+bottom)));

end
    
